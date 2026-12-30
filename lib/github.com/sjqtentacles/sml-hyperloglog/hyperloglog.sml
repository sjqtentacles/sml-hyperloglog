(* hyperloglog.sml - HyperLogLog cardinality sketch.

   Hashing: a dependency-free internal 64-bit FNV-1a (see `fnv1a64` below)
   followed by a MurmurHash3-style `fmix64` finalizer. FNV-1a alone mixes
   bits gradually via repeated XOR/multiply, so for SHORT inputs (a handful
   of ASCII bytes, e.g. "0".."999") its high bits stay close to the offset
   basis's high bits and barely vary between inputs -- verified empirically:
   using raw FNV-1a's top 14 bits as the register index for 1000 sequential
   small-int strings produced only ~90 distinct registers (instead of the
   ~970 the birthday paradox predicts for 1000 balls in 16384 bins), which
   collapsed the cardinality estimate to a small fraction of the truth.
   `fmix64` (from MurmurHash3) is a well-known full-avalanche bit finalizer
   that fixes this: every output bit depends on every input bit. All
   hash-mixing arithmetic uses Word64.word EXPLICITLY (never the default
   `Word` type, which is 32-bit under MLton and a different width under
   Poly/ML) so both compilers walk identical bit patterns.

   Registers are stored as Word8.word (a register value is a leading-zero
   count plus one, at most 64 - p + 1 <= 61 for p >= 4, well within Word8's
   range). Every public operation (`add`, `merge`) copies the backing array
   first, so sketches are persistent values sharing nothing mutable. *)

structure Hyperloglog :> HYPERLOGLOG =
struct

  (* ---------------- FNV-1a 64-bit ---------------- *)
  val fnvOffset : Word64.word = 0wxCBF29CE484222325
  val fnvPrime  : Word64.word = 0wx100000001B3

  fun fnv1a64 (s : string) : Word64.word =
    let
      fun step (c, h) =
        let val h1 = Word64.xorb (h, Word64.fromInt (ord c))
        in Word64.* (h1, fnvPrime) end
    in
      CharVector.foldl step fnvOffset s
    end

  (* MurmurHash3 fmix64 finalizer: full-avalanche 64-bit bit mixer. *)
  fun fmix64 (k0 : Word64.word) : Word64.word =
    let
      val k1 = Word64.xorb (k0, Word64.>> (k0, 0w33))
      val k2 = Word64.* (k1, 0wxFF51AFD7ED558CCD)
      val k3 = Word64.xorb (k2, Word64.>> (k2, 0w33))
      val k4 = Word64.* (k3, 0wxC4CEB9FE1A85EC53)
      val k5 = Word64.xorb (k4, Word64.>> (k4, 0w33))
    in k5 end

  fun hash64 (s : string) : Word64.word = fmix64 (fnv1a64 s)

  (* ---------------- sketch type ---------------- *)
  type t = { p : int, m : int, regs : Word8.word array }

  fun copyArr a = Array.tabulate (Array.length a, fn i => Array.sub (a, i))

  fun precision ({ p, ... } : t) = p
  fun size ({ m, ... } : t) = m

  fun pow2Int p =
    let fun go (0, acc) = acc | go (n, acc) = go (n - 1, acc * 2)
    in go (p, 1) end

  fun empty p =
    if p < 4 orelse p > 16 then raise Fail "Hyperloglog.empty: precision must be in [4,16]"
    else
      let val m = pow2Int p
      in { p = p, m = m, regs = Array.array (m, 0w0 : Word8.word) } end

  (* rho w bits: position (1-indexed, from the most-significant of the low
     `bits` bits) of the leftmost 1-bit in w; bits+1 if w is all zero. *)
  fun rho (w : Word64.word, bits : int) : int =
    let
      fun testBit i =
        Word64.andb (w, Word64.<< (0w1 : Word64.word, Word.fromInt i)) <> 0w0
      fun loop i =
        if i < 0 then bits + 1
        else if testBit i then bits - i
        else loop (i - 1)
    in loop (bits - 1) end

  fun registerOf ({ p, m = _, regs = _ } : t, h : Word64.word) : int * int =
    let
      val bits = 64 - p
      val idx = Word64.toInt (Word64.>> (h, Word.fromInt bits))
      val mask = Word64.>> (Word64.notb (0w0 : Word64.word), Word.fromInt p)
      val w = Word64.andb (h, mask)
    in (idx, rho (w, bits)) end

  fun add (t as { p, m, regs } : t) (s : string) : t =
    let
      val h = hash64 s
      val (idx, r) = registerOf (t, h)
      val r8 = Word8.fromInt r
      val regs' = copyArr regs
      val cur = Array.sub (regs', idx)
    in
      (if Word8.> (r8, cur) then Array.update (regs', idx, r8) else ());
      { p = p, m = m, regs = regs' }
    end

  fun merge (a as { p = pa, m = ma, regs = ra } : t, b as { p = pb, regs = rb, ... } : t) : t =
    if pa <> pb then raise Fail "Hyperloglog.merge: mismatched precision"
    else
      let
        val regs' = Array.tabulate (ma, fn i =>
          let val x = Array.sub (ra, i) and y = Array.sub (rb, i)
          in if Word8.> (x, y) then x else y end)
      in { p = pa, m = ma, regs = regs' } end

  (* The estimator is Ertl's "improved raw estimator" (Otmar Ertl, "New
     cardinality estimation algorithms for HyperLogLog sketches", 2017).  It
     replaces the 2007 formula and its switch to linear counting, which is
     biased by over 2% just above the switch, with one formula for every
     cardinality: `sigma` weighs the registers still at zero and `tau` the
     saturated ones.  Both are series summed until they stop changing.

     That formula is unbiased only for large m: it reads about 1.079/m high
     (7% at p = 4) once every register is in use, which is what the 2007
     paper's alpha_m corrects, and about 0.45 of that while few are.
     `unbias` divides it out. *)

  (* x + sum_{k>=1} x^(2^k) * 2^(k-1), for 0 <= x < 1 *)
  fun sigma (x : real) : real =
    let
      fun go (x, y, z) =
        let val x = x * x
            val z' = z + x * y
        in if Real.== (z', z) then z else go (x, y + y, z') end
    in go (x, 1.0, x) end

  (* (1 - x - sum_{k>=1} (1 - x^(2^-k))^2 * 2^-k) / 3, for 0 <= x <= 1 *)
  fun tau (x : real) : real =
    let
      fun go (x, y, z) =
        let val x = Math.sqrt x
            val y = 0.5 * y
            val d = 1.0 - x
            val z' = z - d * d * y
        in if Real.== (z', z) then z / 3.0 else go (x, y, z') end
    in
      if x <= 0.0 orelse x >= 1.0 then 0.0 else go (x, 1.0, 1.0 - x)
    end

  (* 1 / (2 ln 2) *)
  val alphaInf = 0.72134752044448170368

  fun alphaM (m : int) : real =
    if m = 16 then 0.673
    else if m = 32 then 0.697
    else if m = 64 then 0.709
    else 0.7213 / (1.0 + 1.079 / Real.fromInt m)

  (* The share of the full correction that applies at e/m items per register
     was fitted to simulations at p = 4, 5 and 6; it leaves a mean error under
     0.2% for every p and cardinality tried. *)
  fun unbias (m : int, e : real) : real =
    let
      val load = e / Real.fromInt m
      val share = 1.0 - 0.55 * Math.exp (~ load * (0.33 + 0.04 * load))
    in e / (1.0 + (alphaInf / alphaM m - 1.0) * share) end

  fun estimate ({ p, m, regs } : t) : real =
    let
      val mReal = Real.fromInt m
      val q = 64 - p
      (* counts[k] = number of registers holding k, 0 <= k <= q + 1 *)
      val counts = Array.array (q + 2, 0)
      val () =
        Array.app
          (fn r8 => let val k = Word8.toInt r8
                    in Array.update (counts, k, Array.sub (counts, k) + 1) end)
          regs
      fun count k = Real.fromInt (Array.sub (counts, k))
      fun sum (0, z) = z
        | sum (k, z) = sum (k - 1, 0.5 * (z + count k))
    in
      if Array.sub (counts, 0) = m then 0.0      (* sigma 1 is infinite *)
      else
        let
          val high = sum (q, mReal * tau (1.0 - count (q + 1) / mReal))
          val z = high + mReal * sigma (count 0 / mReal)
        in unbias (m, alphaInf * mReal * mReal / z) end
    end

end

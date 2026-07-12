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

  (* 2.0^n via repeated doubling (no libm call, so bit-identical across
     compilers for the same integer n). *)
  fun pow2Real (n : int) : real =
    let fun go (0, acc) = acc | go (k, acc) = go (k - 1, acc * 2.0)
    in go (n, 1.0) end

  fun alphaM (m : int) : real =
    if m = 16 then 0.673
    else if m = 32 then 0.697
    else if m = 64 then 0.709
    else 0.7213 / (1.0 + 1.079 / Real.fromInt m)

  fun estimate ({ m, regs, ... } : t) : real =
    let
      val mReal = Real.fromInt m
      val sum =
        Array.foldl (fn (r8, acc) => acc + 1.0 / pow2Real (Word8.toInt r8)) 0.0 regs
      val raw = alphaM m * mReal * mReal / sum
      val zeros =
        Array.foldl (fn (r8, acc) => if r8 = 0w0 then acc + 1 else acc) 0 regs
    in
      if raw <= 2.5 * mReal andalso zeros <> 0
      then mReal * Math.ln (mReal / Real.fromInt zeros)
      else raw
    end

end

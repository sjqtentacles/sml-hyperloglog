(* Tests for sml-hyperloglog.

   Since HyperLogLog is a probabilistic sketch (not an exact counter), most
   checks fall into two groups:
     (a) STRUCTURAL / exact checks: things that must hold exactly regardless
         of statistical variance (empty sketch, idempotence at the item
         level, precision validation, merge-with-self).
     (b) STATISTICAL ACCURACY checks: estimate() compared against a ground
         truth computed by a naive exact reference (deduplicating an
         `int list` via `List.exists` / list membership), within a
         generous tolerance derived from HLL's documented relative
         standard error of approximately 1.04 / sqrt(2^p) (see README
         "Accuracy"). For p = 14 that error is about 0.83%; we allow a
         tolerance an order of magnitude looser (10%) to keep the suite
         robust against the sketch's inherent statistical variance, even
         though our inputs are themselves fixed and deterministic. *)

structure Tests =
struct
  open Harness
  structure H = Hyperloglog

  (* naive exact distinct-count over a string list, for ground truth. *)
  fun naiveDistinctCount (xs : string list) : int =
    let
      fun go ([], seen) = seen
        | go (x :: rest, seen) =
            if List.exists (fn y => y = x) seen then go (rest, seen)
            else go (rest, x :: seen)
    in List.length (go (xs, [])) end

  fun relErr (truth : real, est : real) : real =
    Real.abs (est - truth) / truth

  fun buildFrom (p : int) (items : string list) : H.t =
    List.foldl (fn (s, acc) => H.add acc s) (H.empty p) items

  fun runAll () =
    let
      (* ------------- structural / exact ------------- *)
      val () = section "empty / precision / size"
      val e = H.empty 10
      val () = checkInt "precision" (10, H.precision e)
      val () = checkInt "size = 2^p" (1024, H.size e)
      val () = checkReal "empty estimate ~ 0" (0.0, H.estimate e)

      val () = section "empty: precision bounds"
      val () = checkRaises "p = 3 too small" (fn () => H.empty 3)
      val () = checkRaises "p = 17 too large" (fn () => H.empty 17)
      val () = check "p = 4 allowed" (H.precision (H.empty 4) = 4)
      val () = check "p = 16 allowed" (H.precision (H.empty 16) = 16)

      val () = section "idempotence: repeated adds of one item"
      val once = H.add (H.empty 10) "hello"
      val many = List.foldl (fn (_, acc) => H.add acc "hello") (H.empty 10)
                             (List.tabulate (200, fn i => i))
      val () = checkReal "adding same item 200x = adding it once"
                 (H.estimate once, H.estimate many)
      val () = check "single-item estimate is positive" (H.estimate once > 0.0)

      val () = section "merge: mismatched precision raises"
      val () = checkRaises "merge p=10 with p=12"
                 (fn () => H.merge (H.empty 10, H.empty 12))

      val () = section "merge: self-merge does not increase estimate"
      val base = buildFrom 12 (List.tabulate (300, fn i => "item" ^ Int.toString i))
      val selfMerged = H.merge (base, base)
      val () = checkReal "merge(a,a) estimate = estimate a"
                 (H.estimate base, H.estimate selfMerged)

      val () = section "merge: empty is identity"
      val withEmpty = H.merge (base, H.empty 12)
      val () = checkReal "merge(a, empty) = estimate a"
                 (H.estimate base, H.estimate withEmpty)

      (* ------------- statistical accuracy ------------- *)
      val () = section "statistical accuracy: N=1000 distinct items, p=14"
      val p = 14
      val n = 1000
      val items = List.tabulate (n, fn i => Int.toString i)
      val sketch = buildFrom p items
      val est = H.estimate sketch
      val truth = Real.fromInt (naiveDistinctCount items)
      val tol = 0.10 (* 10%: generous multiple of the ~0.8% theoretical RSE at p=14 *)
      val () = checkInt "naive distinct count sanity" (1000, naiveDistinctCount items)
      val () = check ("estimate " ^ Real.fmt (StringCvt.FIX (SOME 2)) est
                       ^ " within 10% of " ^ Real.fmt (StringCvt.FIX (SOME 2)) truth)
                 (relErr (truth, est) <= tol)

      val () = section "statistical accuracy: N=5000 distinct items, p=14"
      val n2 = 5000
      val items2 = List.tabulate (n2, fn i => "elem-" ^ Int.toString i)
      val sketch2 = buildFrom p items2
      val est2 = H.estimate sketch2
      val truth2 = Real.fromInt n2
      val () = check ("estimate " ^ Real.fmt (StringCvt.FIX (SOME 2)) est2
                       ^ " within 10% of " ^ Real.fmt (StringCvt.FIX (SOME 2)) truth2)
                 (relErr (truth2, est2) <= tol)

      (* The 2007 estimator with its switch to linear counting is about 2%
         high just above 2.5 * 2^p items.  100 disjoint sets average the noise
         (3.25% each at p = 10) down to about 0.3%. *)
      val () = section "no bias above 2.5 * 2^p items: p=10, N=2560, 100 sets"
      fun relErrOfSet k =
        let
          val pre = "set" ^ Int.toString k ^ "-"
          val sk = buildFrom 10 (List.tabulate (2560, fn i => pre ^ Int.toString i))
        in H.estimate sk / 2560.0 - 1.0 end
      val errs = List.tabulate (100, relErrOfSet)
      val mean = List.foldl (op +) 0.0 errs / 100.0
      val () = check ("mean error " ^ Real.fmt (StringCvt.FIX (SOME 4)) mean
                       ^ " within 1%") (Real.abs mean <= 0.01)

      (* Ertl's formula alone reads 7% high at p = 4 and 3.5% at p = 5; the
         2007 one is 6% high at p = 4, N = 16.  The noise of these means is
         0.6% or less. *)
      val () = section "low precision: mean error over 2000 sets"
      fun meanErr (lp, n) =
        let
          fun one k =
            let val pre = Int.toString k ^ "/"
                fun go (i, sk) =
                  if i = n then sk else go (i + 1, H.add sk (pre ^ Int.toString i))
            in H.estimate (go (0, H.empty lp)) / Real.fromInt n - 1.0 end
          fun total (k, acc) = if k = 2000 then acc else total (k + 1, acc + one k)
        in total (0, 0.0) / 2000.0 end
      val () =
        List.app
          (fn (lp, n) =>
             check ("p = " ^ Int.toString lp ^ ", N = " ^ Int.toString n
                     ^ ": within 2%") (Real.abs (meanErr (lp, n)) <= 0.02))
          [(4, 2), (4, 16), (4, 160), (5, 160)]

      val () = section "low precision, N=1000: within 3 standard errors"
      val () =
        List.app
          (fn lp =>
             let
               val sk = buildFrom lp items
               val se = 1.04 / Math.sqrt (Real.fromInt (H.size sk))
             in check ("p = " ^ Int.toString lp)
                  (relErr (1000.0, H.estimate sk) <= 3.0 * se) end)
          [4, 5, 6, 7]

      (* ------------- merge property ------------- *)
      val () = section "merge: disjoint sets ~ sum of estimates"
      val setA = List.tabulate (500, fn i => "A-" ^ Int.toString i)
      val setB = List.tabulate (500, fn i => "B-" ^ Int.toString i)
      val skA = buildFrom p setA
      val skB = buildFrom p setB
      val merged = H.merge (skA, skB)
      val estMerged = H.estimate merged
      val truthMerged = 1000.0 (* disjoint prefixes -> exactly 1000 distinct strings *)
      val () = check ("merged estimate " ^ Real.fmt (StringCvt.FIX (SOME 2)) estMerged
                       ^ " within 10% of " ^ Real.fmt (StringCvt.FIX (SOME 2)) truthMerged)
                 (relErr (truthMerged, estMerged) <= tol)
      val () = check "merged estimate exceeds either individual estimate"
                 (estMerged > H.estimate skA andalso estMerged > H.estimate skB)

      val () = section "merge: overlapping sets merge to union size (not sum)"
      val setC = List.tabulate (600, fn i => "X-" ^ Int.toString i)
      val setD = List.tabulate (600, fn i => "X-" ^ Int.toString (i + 300)) (* overlap 300..599 *)
      val skC = buildFrom p setC
      val skD = buildFrom p setD
      val mergedCD = H.merge (skC, skD)
      val estCD = H.estimate mergedCD
      val truthCD = 900.0 (* union size: 0..899 *)
      val () = check ("overlapping-merge estimate " ^ Real.fmt (StringCvt.FIX (SOME 2)) estCD
                       ^ " within 10% of " ^ Real.fmt (StringCvt.FIX (SOME 2)) truthCD)
                 (relErr (truthCD, estCD) <= tol)
    in
      Harness.run ()
    end

  val run = runAll
end

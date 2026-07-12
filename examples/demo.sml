(* demo.sml - HyperLogLog cardinality estimation walkthrough. Deterministic:
   identical output on every run and both compilers. Never uses
   Real.toString (renders differently across MLton/Poly/ML); all reals go
   through a fixed-decimal formatter. *)

structure H = Hyperloglog

fun fmtR r = Real.fmt (StringCvt.FIX (SOME 2)) (if Real.== (r, 0.0) then 0.0 else r)

val () = print "HyperLogLog (p = 14, 16384 registers):\n"

val items1000 = List.tabulate (1000, fn i => Int.toString i)
val sk1000 = List.foldl (fn (s, acc) => H.add acc s) (H.empty 14) items1000
val () = print ("  1000 distinct items    -> estimate " ^ fmtR (H.estimate sk1000) ^ "\n")

val skRepeat = List.foldl (fn (_, acc) => H.add acc "constant-item")
                           (H.empty 14) (List.tabulate (500, fn i => i))
val () = print ("  same item added 500x   -> estimate " ^ fmtR (H.estimate skRepeat) ^ "\n")

val setA = List.tabulate (500, fn i => "A-" ^ Int.toString i)
val setB = List.tabulate (500, fn i => "B-" ^ Int.toString i)
val skA = List.foldl (fn (s, acc) => H.add acc s) (H.empty 14) setA
val skB = List.foldl (fn (s, acc) => H.add acc s) (H.empty 14) setB
val skUnion = H.merge (skA, skB)
val () = print "\nMerge (disjoint sets, 500 + 500 distinct items):\n"
val () = print ("  estimate(A)             = " ^ fmtR (H.estimate skA) ^ "\n")
val () = print ("  estimate(B)             = " ^ fmtR (H.estimate skB) ^ "\n")
val () = print ("  estimate(merge(A,B))    = " ^ fmtR (H.estimate skUnion) ^ "\n")

val setC = List.tabulate (600, fn i => "X-" ^ Int.toString i)
val setD = List.tabulate (600, fn i => "X-" ^ Int.toString (i + 300))
val skC = List.foldl (fn (s, acc) => H.add acc s) (H.empty 14) setC
val skD = List.foldl (fn (s, acc) => H.add acc s) (H.empty 14) setD
val skOverlap = H.merge (skC, skD)
val () = print "\nMerge (overlapping sets, [0,600) and [300,900), true union = 900):\n"
val () = print ("  estimate(C)             = " ^ fmtR (H.estimate skC) ^ "\n")
val () = print ("  estimate(D)             = " ^ fmtR (H.estimate skD) ^ "\n")
val () = print ("  estimate(merge(C,D))    = " ^ fmtR (H.estimate skOverlap) ^ "\n")

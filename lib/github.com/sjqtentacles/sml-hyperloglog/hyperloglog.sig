(* hyperloglog.sig

   HyperLogLog: a probabilistic sketch for estimating the cardinality
   (number of distinct elements) of a multiset, in pure Standard ML.

   Core idea (Flajolet, Fusy, Gandouet, Meunier 2007): hash each item to a
   uniformly-distributed bit string; use the first `p` bits to pick one of
   `2^p` registers, and count the number of leading zeros in the *rest* of
   the hash (plus one) as an observation of a geometric random variable.
   Each register keeps only the maximum such observation ever seen. The
   harmonic mean of `2^register` across all registers, scaled by a bias
   constant `alpha_m`, estimates the cardinality using far less memory than
   storing the distinct elements themselves (2^p small counters instead of
   the whole set).

   The sketch is *persistent* at the API level: `add` and `merge` return a
   new sketch and never mutate their arguments. Hashing uses a
   dependency-free internal 64-bit FNV-1a; no FFI, threads, clock, or
   environment-drawn randomness, so the same inputs always produce the same
   outputs under MLton and Poly/ML.

   This is a probabilistic sketch, not an exact counter: `estimate` has a
   documented relative standard error of approximately `1.04 / sqrt(2^p)`
   (see README "Accuracy" section). *)

signature HYPERLOGLOG =
sig
  type t

  (* empty p: a fresh sketch with 2^p registers. p must be in [4, 16]
     (2^4 = 16 registers minimum for the estimator to be meaningful, 2^16
     is a generous practical upper bound); raises Fail outside that range. *)
  val empty : int -> t

  (* the precision p the sketch was created with. *)
  val precision : t -> int

  (* number of registers, i.e. 2^(precision t). *)
  val size : t -> int

  (* add t s: returns a new sketch with s's hash folded in. Adding the same
     item any number of times never changes the estimate beyond the first
     addition (HLL estimates SET cardinality, not multiplicity). *)
  val add : t -> string -> t

  (* current cardinality estimate. Never negative. *)
  val estimate : t -> real

  (* merge (a, b): the union sketch, taking the register-wise max. Requires
     `precision a = precision b`; raises Fail otherwise. Merging estimates
     the cardinality of the union of the two original sets. *)
  val merge : t * t -> t
end

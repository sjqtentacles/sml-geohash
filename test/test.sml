(* Tests for sml-geohash. Primary vectors and the algorithm itself are from
   the Wikipedia "Geohash" article, section "Technical description" ->
   "Algorithm and example" (https://en.wikipedia.org/wiki/Geohash), which
   works the geohash "ezs42" example in full: base32 -> 5-bit groups ->
   interleaved longitude/latitude bit streams -> per-bit range bisection ->
   a table of min/mid/max/mean-value/error for every bit of both streams.
   The exact reference center values used below (42.60498046875,
   -5.60302734375) were derived by replaying that same bisection table to
   full double precision (both endpoints are exact dyadic fractions, so
   this is not a rounding artifact). The precision/error-bound table is
   from the same article's "Digits and precision in km" section.

   NEVER print/compare reals via Real.toString/Real.==; see `fmtR` and the
   tolerance-based `checkR`/`near` helpers below. *)

structure Tests =
struct
  open Harness
  structure G = Geohash

  (* Fixed-decimal real formatter (never Real.toString), with a leading "-"
     (not SML's "~") for negatives, per house rules. *)
  fun fmtR r =
    let val s = Real.fmt (StringCvt.FIX (SOME 8)) (if Real.== (r, 0.0) then 0.0 else r)
    in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end

  fun near tol (a, b) = Real.abs (a - b) <= tol

  (* Real comparisons always go through `check` with an explicit tolerance,
     never through Harness.checkReal/checkRealTol (whose failure-path detail
     message uses Real.toString) and never Real.==. *)
  fun checkR tol name (expected, actual) =
    check (name ^ " (expected " ^ fmtR expected ^ ", got " ^ fmtR actual ^ ")")
          (near tol (expected, actual))

  (* Exact power of two via repeated real multiplication -- deterministic,
     bit-identical on both compilers (no libm Math.pow involved). *)
  fun pow2r n = if n <= 0 then 1.0 else 2.0 * pow2r (n - 1)

  (* Bits assigned to longitude/latitude for a `precision`-character geohash:
     bit 0 (of 5*precision total bits) is longitude, alternating thereafter
     (Wikipedia "Algorithm and example"). *)
  fun lonBits precision = (5 * precision + 1) div 2
  fun latBits precision = (5 * precision) div 2

  (* Max distance from the decoded center to the true encoded point: half
     the width of the final bisected interval. *)
  fun lonTol precision = 360.0 / pow2r (lonBits precision + 1)
  fun latTol precision = 180.0 / pow2r (latBits precision + 1)

  fun runAll () =
    let
      val () = section "decode \"ezs42\" (Wikipedia Geohash, worked example)"
      val ezs42 = G.decode "ezs42"
      val () = check "decode \"ezs42\" succeeds" (isSome ezs42)
      val {lat, lon} = valOf ezs42

      (* Documented bounding box from the article's bit-by-bit table: final
         (green) latitude interval [42.583,42.627], longitude interval
         [-5.625,-5.580] (3-decimal-place rounding in the article). *)
      val () = check "lat within documented bounding box [42.583,42.627]"
                 (lat > 42.583 andalso lat < 42.627)
      val () = check "lon within documented bounding box [-5.625,-5.580]"
                 (lon > ~5.625 andalso lon < ~5.580)

      (* Exact reference values (full double precision, both dyadic exact). *)
      val () = checkR 1E~12 "lat exact center" (42.60498046875, lat)
      val () = checkR 1E~12 "lon exact center" (~5.60302734375, lon)

      val () = section "encode reproduces \"ezs42\" from its own exact center"
      val () = checkString "encode(decode(\"ezs42\"), 5) = \"ezs42\""
                 ("ezs42", G.encode {lat = 42.60498046875, lon = ~5.60302734375} 5)

      val () = section "encode/decode round trip at varying precision \
                        \(Eiffel Tower, 48.8584N 2.2945E)"
      val eiffel = {lat = 48.8584, lon = 2.2945}
      fun roundTripAt precision =
        let
          val hash = G.encode eiffel precision
          val () = checkInt ("precision " ^ Int.toString precision
                              ^ ": geohash length") (precision, String.size hash)
          val decoded = G.decode hash
          val () = check ("precision " ^ Int.toString precision ^ ": decodes")
                     (isSome decoded)
          val {lat = lat', lon = lon'} = valOf decoded
        in
          checkR (latTol precision)
            ("precision " ^ Int.toString precision ^ ": lat within cell tolerance")
            (#lat eiffel, lat');
          checkR (lonTol precision)
            ("precision " ^ Int.toString precision ^ ": lon within cell tolerance")
            (#lon eiffel, lon')
        end
      val () = List.app roundTripAt [5, 8, 10, 12]

      val () = section "encode: edge cases"
      val () = checkString "precision 0 -> empty string" ("", G.encode eiffel 0)
      val () = checkString "precision <0 -> empty string" ("", G.encode eiffel ~3)
      val () = checkInt "precision 1 -> length 1" (1, String.size (G.encode eiffel 1))
      (* Boundary lat/lon must not raise. *)
      val () = check "north pole doesn't raise"
                 (size (G.encode {lat = 90.0, lon = 0.0} 6) = 6)
      val () = check "south pole doesn't raise"
                 (size (G.encode {lat = ~90.0, lon = 0.0} 6) = 6)
      val () = check "antimeridian (+180) doesn't raise"
                 (size (G.encode {lat = 0.0, lon = 180.0} 6) = 6)
      val () = check "antimeridian (-180) doesn't raise"
                 (size (G.encode {lat = 0.0, lon = ~180.0} 6) = 6)

      val () = section "decode: malformed input -> NONE"
      val () = check "empty string" (not (isSome (G.decode "")))
      val () = check "contains 'a' (excluded from geohash alphabet)"
                 (not (isSome (G.decode "abc12")))
      val () = check "contains 'i' (excluded from geohash alphabet)"
                 (not (isSome (G.decode "ezi42")))
      val () = check "contains 'l' (excluded from geohash alphabet)"
                 (not (isSome (G.decode "ezl42")))
      val () = check "contains 'o' (excluded from geohash alphabet)"
                 (not (isSome (G.decode "ezo42")))
      val () = check "contains uppercase (not accepted)"
                 (not (isSome (G.decode "EZS42")))
      val () = check "contains space" (not (isSome (G.decode "ez 42")))

      val () = section "neighbors: structural properties"
      val nb = G.neighbors "ezs42"
      val () = checkInt "n has same length"  (5, String.size (#n nb))
      val () = checkInt "s has same length"  (5, String.size (#s nb))
      val () = checkInt "e has same length"  (5, String.size (#e nb))
      val () = checkInt "w has same length"  (5, String.size (#w nb))
      val () = checkInt "ne has same length" (5, String.size (#ne nb))
      val () = checkInt "nw has same length" (5, String.size (#nw nb))
      val () = checkInt "se has same length" (5, String.size (#se nb))
      val () = checkInt "sw has same length" (5, String.size (#sw nb))
      val () = check "n <> s" (#n nb <> #s nb)
      val () = check "e <> w" (#e nb <> #w nb)
      val () = check "n, s, e, w, ne, nw, se, sw all distinct from \"ezs42\""
                 (List.all (fn h => h <> "ezs42")
                    [#n nb, #s nb, #e nb, #w nb, #ne nb, #nw nb, #se nb, #sw nb])

      val () = section "neighbors: directional correctness (interior point, \
                        \away from poles/antimeridian)"
      (* Eiffel Tower at precision 7: well away from any boundary, so
         "north increases latitude" etc. hold without wraparound/clamping
         complications. *)
      val eiffelHash = G.encode eiffel 7
      val enb = G.neighbors eiffelHash
      val {lat = clat, lon = clon} = valOf (G.decode eiffelHash)
      val {lat = nlat, lon = nlon} = valOf (G.decode (#n enb))
      val {lat = slat, lon = slon} = valOf (G.decode (#s enb))
      val {lat = elat, lon = elon} = valOf (G.decode (#e enb))
      val {lat = wlat, lon = wlon} = valOf (G.decode (#w enb))
      val {lat = nelat, lon = nelon} = valOf (G.decode (#ne enb))
      val () = check "n: strictly north of center"  (nlat > clat)
      val () = check "s: strictly south of center"  (slat < clat)
      val () = check "e: strictly east of center"   (elon > clon)
      val () = check "w: strictly west of center"   (wlon < clon)
      val () = check "ne: north of center"          (nelat > clat)
      val () = check "ne: east of center"            (nelon > clon)
      val () = check "n and s roughly symmetric about center"
                 (near (2.0 * latTol 7) (clat - slat, nlat - clat))
      val () = check "e and w roughly symmetric about center"
                 (near (2.0 * lonTol 7) (clon - wlon, elon - clon))

      val () = section "neighbors: raises on invalid geohash"
      val () = checkRaises "empty string" (fn () => G.neighbors "")
      val () = checkRaises "invalid character 'a'" (fn () => G.neighbors "abc12")

      val () = section "neighbors: cells next to a pole"
      fun opt NONE = "NONE" | opt (SOME s) = s
      val dirs = [G.N, G.NE, G.E, G.SE, G.S, G.SW, G.W, G.NW]
      fun ring s = List.map (opt o G.neighbor s) dirs
      val () = checkStringList "\"u\" has nothing to the north"
                 (["NONE", "NONE", "v", "t", "s", "e", "g", "NONE"], ring "u")
      val () = checkStringList "\"0\" has nothing to the south, wraps west"
                 (["2", "3", "1", "NONE", "NONE", "NONE", "p", "r"], ring "0")
      val () = checkStringList "neighborList \"u\"" (["v", "t", "s", "e", "g"], G.neighborList "u")
      val () = checkString "neighbor \"upbpb\" N" ("NONE", opt (G.neighbor "upbpb" G.N))
      val () = checkString "record form still clamps" ("u", #n (G.neighbors "u"))
      val () = checkRaises "neighbor: invalid" (fn () => G.neighbor "abc12" G.N)
      val () = checkRaises "neighborList: empty" (fn () => G.neighborList "")

      (* Every 2-character cell: 64 of the 1024 touch a pole and have 5
         neighbors, the rest have 8; all distinct, never the cell itself, and
         each one's opposite neighbor is the cell again. *)
      val digits = List.map str (String.explode "0123456789bcdefghjkmnpqrstuvwxyz")
      val cells = List.concat (List.map (fn a => List.map (fn b => a ^ b) digits) digits)
      fun distinct [] = true
        | distinct (x :: xs) = not (List.exists (fn y => y = x) xs) andalso distinct xs
      val () = check "all neighbor lists are distinct cells"
                 (List.all (fn c => distinct (c :: G.neighborList c)) cells)
      val () = checkInt "cells with 5 neighbors"
                 (64, List.length (List.filter (fn c => List.length (G.neighborList c) = 5) cells))
      val () = checkInt "cells with 8 neighbors"
                 (960, List.length (List.filter (fn c => List.length (G.neighborList c) = 8) cells))
      fun returns (d, back) c =
        case G.neighbor c d of NONE => true | SOME c' => G.neighbor c' back = SOME c
      val () = check "opposite steps cancel"
                 (List.all (fn p => List.all (returns p) cells)
                    [(G.N, G.S), (G.NE, G.SW), (G.E, G.W), (G.SE, G.NW)])

      val () = section "neighbors: hashes longer than a real can resolve"
      val long = G.encode eiffel 22
      val lnb = G.neighbors long
      val lring = [#n lnb, #ne lnb, #e lnb, #se lnb, #s lnb, #sw lnb, #w lnb, #nw lnb]
      val () = check "22 characters: 8 distinct neighbors" (distinct (long :: lring))
      val () = check "22 characters: same length" (List.all (fn h => size h = 22) lring)
      val () = checkString "east then west returns" (long, #w (G.neighbors (#e lnb)))

      val () = section "encode: NaN and infinities"
      val nan = 0.0 / 0.0
      fun domain f = (ignore (f ()); false) handle Domain => true | _ => false
      val () = check "NaN latitude raises Domain"
                 (domain (fn () => G.encode {lat = nan, lon = 2.2945} 5))
      val () = check "NaN longitude raises Domain"
                 (domain (fn () => G.encode {lat = 48.8584, lon = nan} 5))
      val () = checkString "infinities clamp"
                 (G.encode {lat = 90.0, lon = ~180.0} 5,
                  G.encode {lat = Real.posInf, lon = Real.negInf} 5)
    in
      Harness.run ()
    end

  val run = runAll
end

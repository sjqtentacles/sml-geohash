(* demo.sml - encode/decode the Wikipedia "ezs42" example and the Eiffel
   Tower's coordinates, plus a neighbors walkthrough. Deterministic:
   identical output on every run and both compilers. *)

structure G = Geohash

(* Fixed-decimal formatter -- never Real.toString/Real.==, and a leading
   "-" (not SML's "~") for negatives, per house rules. *)
fun fmtR r =
  let val s = Real.fmt (StringCvt.FIX (SOME 6)) (if Real.== (r, 0.0) then 0.0 else r)
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end

fun showPoint {lat, lon} = "{lat=" ^ fmtR lat ^ ", lon=" ^ fmtR lon ^ "}"

val () = print "Geohash \"ezs42\" (Wikipedia's own worked example):\n"
val () = print ("  decode \"ezs42\" = " ^ showPoint (valOf (G.decode "ezs42")) ^ "\n")

val () = print "\nEiffel Tower (48.8584N, 2.2945E) at increasing precision:\n"
val eiffel = {lat = 48.8584, lon = 2.2945}
val () =
  List.app
    (fn p =>
       let
         val hash = G.encode eiffel p
         val decoded = showPoint (valOf (G.decode hash))
       in
         print ("  precision " ^ Int.toString p ^ ": \"" ^ hash ^ "\" -> " ^ decoded ^ "\n")
       end)
    [5, 8, 10, 12]

val () = print "\nNeighbors of the Eiffel Tower's precision-7 geohash:\n"
val eiffelHash = G.encode eiffel 7
val nb = G.neighbors eiffelHash
val () = print ("  center: \"" ^ eiffelHash ^ "\"\n")
val () = print ("  n=" ^ #n nb ^ "  s=" ^ #s nb ^ "  e=" ^ #e nb ^ "  w=" ^ #w nb ^ "\n")
val () = print ("  ne=" ^ #ne nb ^ " nw=" ^ #nw nb ^ " se=" ^ #se nb ^ " sw=" ^ #sw nb ^ "\n")

(* geohash.sml

   Real-arithmetic bisection implementation of Geohash, following the
   Wikipedia "Geohash" article's "Technical description" / "Algorithm and
   example" section. See geohash.sig for the bit-interleaving convention
   and the base32 alphabet. *)

structure Geohash :> GEOHASH =
struct
  (* "0123456789bcdefghjkmnpqrstuvwxyz" -- digits 0-9 then all lowercase
     letters except a, i, l, o. Index = value 0..31. *)
  val alphabet = "0123456789bcdefghjkmnpqrstuvwxyz"

  fun clamp (lo, hi, v) = if v < lo then lo else if v > hi then hi else v

  fun clampLat lat = clamp (~90.0, 90.0, lat)
  fun clampLon lon = clamp (~180.0, 180.0, lon)

  (* One bisection step: given the current [lo,hi] range and whether the
     value falls in the upper half, return (bit, newLo, newHi). *)
  fun step (lo, hi, v) =
    let val mid = (lo + hi) / 2.0
    in if v >= mid then (1, mid, hi) else (0, lo, mid)
    end

  (* ---- encode ---- *)

  fun encode {lat, lon} precision =
    if precision <= 0 then ""
    else
      let
        val lat = clampLat lat
        val lon = clampLon lon

        (* bitIdx: global bit index, 0-based, even -> longitude, odd ->
           latitude (Wikipedia: "the digits in the even positions form the
           longitude code ... while the digits in the odd positions form
           the latitude code"). curVal/curBits: partially-built 5-bit
           group for the character currently being assembled. *)
        fun loop (bitIdx, latLo, latHi, lonLo, lonHi, curVal, curBits,
                  charsAcc, charsCount) =
          if charsCount >= precision then
            String.implode (List.rev charsAcc)
          else
            let
              val isLon = (bitIdx mod 2 = 0)
              val (bit, latLo', latHi', lonLo', lonHi') =
                if isLon then
                  let val (b, lo', hi') = step (lonLo, lonHi, lon)
                  in (b, latLo, latHi, lo', hi')
                  end
                else
                  let val (b, lo', hi') = step (latLo, latHi, lat)
                  in (b, lo', hi', lonLo, lonHi)
                  end
              val curVal' = curVal * 2 + bit
              val curBits' = curBits + 1
            in
              if curBits' = 5 then
                loop (bitIdx + 1, latLo', latHi', lonLo', lonHi', 0, 0,
                      String.sub (alphabet, curVal') :: charsAcc,
                      charsCount + 1)
              else
                loop (bitIdx + 1, latLo', latHi', lonLo', lonHi',
                      curVal', curBits', charsAcc, charsCount)
            end
      in
        loop (0, ~90.0, 90.0, ~180.0, 180.0, 0, 0, [], 0)
      end

  (* ---- decode ---- *)

  fun digitValue c =
    let
      fun find i =
        if i >= String.size alphabet then NONE
        else if String.sub (alphabet, i) = c then SOME i
        else find (i + 1)
    in
      find 0
    end

  (* Internal: decode to the full bounding box, not just its center; used
     by both `decode` and `neighbors`. *)
  fun decodeBox s =
    if String.size s = 0 then NONE
    else
      let
        fun applyBit (bitIdx, latLo, latHi, lonLo, lonHi, bit) =
          if bitIdx mod 2 = 0 then
            let val mid = (lonLo + lonHi) / 2.0
            in if bit = 1 then (latLo, latHi, mid, lonHi)
               else (latLo, latHi, lonLo, mid)
            end
          else
            let val mid = (latLo + latHi) / 2.0
            in if bit = 1 then (mid, latHi, lonLo, lonHi)
               else (latLo, mid, lonLo, lonHi)
            end

        fun bitsOfDigit v = [ (v div 16) mod 2, (v div 8) mod 2,
                               (v div 4) mod 2, (v div 2) mod 2, v mod 2 ]

        fun processChar (c, stateOpt) =
          case stateOpt of
            NONE => NONE
          | SOME (bitIdx, latLo, latHi, lonLo, lonHi) =>
              case digitValue c of
                NONE => NONE
              | SOME v =>
                  let
                    fun applyBits ([], bitIdx, latLo, latHi, lonLo, lonHi) =
                          SOME (bitIdx, latLo, latHi, lonLo, lonHi)
                      | applyBits (bit :: bits, bitIdx, latLo, latHi, lonLo, lonHi) =
                          let
                            val (latLo', latHi', lonLo', lonHi') =
                              applyBit (bitIdx, latLo, latHi, lonLo, lonHi, bit)
                          in
                            applyBits (bits, bitIdx + 1, latLo', latHi', lonLo', lonHi')
                          end
                  in
                    applyBits (bitsOfDigit v, bitIdx, latLo, latHi, lonLo, lonHi)
                  end
      in
        List.foldl
          (fn (c, acc) => case acc of NONE => NONE | SOME st => processChar (c, SOME st))
          (SOME (0, ~90.0, 90.0, ~180.0, 180.0))
          (String.explode s)
      end

  fun decode s =
    case decodeBox s of
      NONE => NONE
    | SOME (_, latLo, latHi, lonLo, lonHi) =>
        SOME {lat = (latLo + latHi) / 2.0, lon = (lonLo + lonHi) / 2.0}

  (* ---- neighbors ---- *)

  (* Normalize a longitude into [-180,180). *)
  fun wrapLon lon =
    let
      val shifted = lon + 180.0
      val m = Real.rem (shifted, 360.0)
      val m' = if m < 0.0 then m + 360.0 else m
    in
      m' - 180.0
    end

  fun neighbors s =
    case decodeBox s of
      NONE => raise Fail "Geohash.neighbors: invalid geohash"
    | SOME (_, latLo, latHi, lonLo, lonHi) =>
        let
          val precision = String.size s
          val height = latHi - latLo
          val width = lonHi - lonLo
          val clat = (latLo + latHi) / 2.0
          val clon = (lonLo + lonHi) / 2.0
          val nLat = clampLat (clat + height)
          val sLat = clampLat (clat - height)
          val eLon = wrapLon (clon + width)
          val wLon = wrapLon (clon - width)
          fun enc lat lon = encode {lat = lat, lon = lon} precision
        in
          { n  = enc nLat clon,
            s  = enc sLat clon,
            e  = enc clat eLon,
            w  = enc clat wLon,
            ne = enc nLat eLon,
            nw = enc nLat wLon,
            se = enc sLat eLon,
            sw = enc sLat wLon }
        end
end

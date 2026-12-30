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
    else if Real.isNan lat orelse Real.isNan lon then raise Domain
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

  (* Internal: decode to the full bounding box, not just its center. *)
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

  datatype direction = N | NE | E | SE | S | SW | W | NW

  (* A cell is a column (its longitude bits) and a row (its latitude bits) of
     the grid at its precision. Working on these integers keeps neighbors exact
     at every length, where stepping a `real` center would run out of bits. *)
  type grid = { col : IntInf.int, row : IntInf.int
              , cols : IntInf.int, rows : IntInf.int }

  fun toGrid name s : grid =
    let
      fun bit (b, (isLon, {col, row, cols, rows})) =
        (not isLon,
         if isLon then {col = 2 * col + b, row = row, cols = 2 * cols, rows = rows}
         else {col = col, row = 2 * row + b, cols = cols, rows = 2 * rows})
      fun char (c, st) =
        case digitValue c of
          NONE => raise Fail (name ^ ": invalid geohash")
        | SOME v =>
            List.foldl (fn (d, st) => bit (IntInf.fromInt (v div d mod 2), st)) st
              [16, 8, 4, 2, 1]
    in
      if s = "" then raise Fail (name ^ ": invalid geohash")
      else #2 (List.foldl char (true, {col = 0, row = 0, cols = 1, rows = 1})
                 (String.explode s))
    end

  (* The geohash of `precision` characters at (col, row), built from the last
     character back. The last bit is a longitude bit iff 5*precision is odd. *)
  fun fromGrid precision (col, row) =
    let
      fun digit (0, _, isLon, col, row, v) = (v, isLon, col, row)
        | digit (k, weight, isLon, col, row, v) =
            let
              val src = if isLon then col else row
              val v' = v + weight * IntInf.toInt (src mod 2)
            in
              if isLon then digit (k - 1, 2 * weight, false, col div 2, row, v')
              else digit (k - 1, 2 * weight, true, col, row div 2, v')
            end
      fun go (0, _, _, _, acc) = String.implode acc
        | go (k, isLon, col, row, acc) =
            let val (v, isLon', col', row') = digit (5, 1, isLon, col, row, 0)
            in go (k - 1, isLon', col', row', String.sub (alphabet, v) :: acc) end
    in
      go (precision, precision mod 2 = 1, col, row, [])
    end

  (* One step in each axis: longitude wraps at the antimeridian; NONE past a
     pole. *)
  fun stepGrid ({col, row, cols, rows} : grid) (dCol, dRow) =
    let val row' = row + dRow
    in if row' < 0 orelse row' >= rows then NONE
       else SOME ((col + dCol) mod cols, row')
    end

  fun offset d : IntInf.int * IntInf.int =
    case d of
      N => (0, 1) | NE => (1, 1) | E => (1, 0) | SE => (1, ~1)
    | S => (0, ~1) | SW => (~1, ~1) | W => (~1, 0) | NW => (~1, 1)

  fun neighbor s d =
    Option.map (fromGrid (String.size s))
      (stepGrid (toGrid "Geohash.neighbor" s) (offset d))

  fun neighborList s =
    let val g = toGrid "Geohash.neighborList" s
    in List.map (fromGrid (String.size s))
         (List.mapPartial (stepGrid g o offset) [N, NE, E, SE, S, SW, W, NW])
    end

  fun neighbors s =
    let
      val g = toGrid "Geohash.neighbors" s
      (* past a pole, stay in the same row *)
      fun at (dCol, dRow) =
        fromGrid (String.size s)
          (case stepGrid g (dCol, dRow) of
             SOME cell => cell
           | NONE => valOf (stepGrid g (dCol, 0)))
      val at = at o offset
    in
      { n = at N, s = at S, e = at E, w = at W,
        ne = at NE, nw = at NW, se = at SE, sw = at SW }
    end
end

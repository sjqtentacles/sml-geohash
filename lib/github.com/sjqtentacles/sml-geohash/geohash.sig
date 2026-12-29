(* geohash.sig

   Geohash geocoding: interleaved binary bisection of latitude/longitude
   ranges, packed 5 bits per character into the geohash base32 alphabet
   "0123456789bcdefghjkmnpqrstuvwxyz" (all digits and lowercase letters
   except "a", "i", "l", "o" -- NOT the RFC 4648 base32 alphabet). See the
   Wikipedia "Geohash" article, "Technical description" section, and
   geohash.org, for the reference description this implementation follows.

   Variant B (per the sjqtentacles SML playbook): encode/decode work
   directly in `real` arithmetic via bisection of the [-90,90] latitude and
   [-180,180] longitude ranges -- no fixed-point/Word bit-packing -- which
   is the more portable, Poly/ML-from-source-friendly approach for a
   real-arithmetic-heavy library.

   Bit interleaving order (Wikipedia "Algorithm and example"): bit 0 (the
   first/most-significant bit of the first character) always narrows
   *longitude*; bits alternate longitude, latitude, longitude, latitude, ...
   thereafter (even bit index -> longitude, odd -> latitude). At each step
   the current range [lo,hi] is bisected at mid = (lo+hi)/2; a 1 bit means
   "value >= mid, take the upper half [mid,hi]", a 0 bit means "take the
   lower half [lo,mid]".

   Reals: compare with an epsilon, never `=`; format with a fixed-decimal
   formatter, never `Real.toString` (see test/test.sml and examples/demo.sml
   for the `fmtR` helper). *)

signature GEOHASH =
sig
  (* encode {lat,lon} precision: geohash of `precision` base32 characters
     (5*precision bits of interleaved bisection) for the given coordinate.
     `lat` and `lon` are silently clamped into [-90,90] / [-180,180] before
     bisection (so e.g. lon = 180.0 behaves like lon = -180.0, the same
     point on the antimeridian). precision <= 0 returns "".
     Raises Domain if a coordinate is NaN (and precision > 0). A `real`
     carries about 20 characters: beyond that the bisection range is narrower
     than the spacing of reals and further characters say nothing about the
     point. *)
  val encode : {lat : real, lon : real} -> int -> string

  (* decode s: the CENTER of the bounding box that geohash `s` represents,
     i.e. the midpoint of the latitude/longitude ranges left after
     bisecting once per character's 5 bits. NONE if `s` is empty or
     contains a character outside the geohash base32 alphabet. *)
  val decode : string -> {lat : real, lon : real} option

  (* neighbor s dir: the geohash of the same length whose cell touches `s`'s
     cell in direction `dir`. Longitude wraps at the +-180 antimeridian; NONE
     if the step would pass a pole. Computed on the cell's integer row and
     column, so it is exact at every length. Raises Fail if `s` is not a valid
     geohash (i.e. if `decode s` would return NONE). *)
  datatype direction = N | NE | E | SE | S | SW | W | NW
  val neighbor : string -> direction -> string option

  (* neighborList s: the neighbors that exist, clockwise from north: 8 of them,
     or 5 for a cell in the row next to a pole. Raises Fail as `neighbor`. *)
  val neighborList : string -> string list

  (* neighbors s: all 8 directions as a record. The record cannot express a
     missing neighbor, so next to a pole latitude clamps: a step past the pole
     stays in the same row, which makes `n` (or `s`) the cell `s` itself and
     the two diagonals equal to `e` and `w`. Use `neighbor` or `neighborList`
     where that matters. Raises Fail as `neighbor`. *)
  val neighbors : string ->
    {n : string, s : string, e : string, w : string,
     ne : string, nw : string, se : string, sw : string}
end

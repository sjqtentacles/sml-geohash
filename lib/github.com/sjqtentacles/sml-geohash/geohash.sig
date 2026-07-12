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
     point on the antimeridian). precision <= 0 returns "". *)
  val encode : {lat : real, lon : real} -> int -> string

  (* decode s: the CENTER of the bounding box that geohash `s` represents,
     i.e. the midpoint of the latitude/longitude ranges left after
     bisecting once per character's 5 bits. NONE if `s` is empty or
     contains a character outside the geohash base32 alphabet. *)
  val decode : string -> {lat : real, lon : real} option

  (* neighbors s: the 8 geohashes of the same length (== String.size s)
     adjacent to `s`'s cell, computed the way most geohash libraries do it:
     take `s`'s bounding-box width/height as the cell size, step the CENTER
     of `s` by one cell size in each compass direction (longitude wraps at
     the +-180 antimeridian; latitude clamps, does not wrap, at the poles),
     and re-encode each stepped point at the same precision. This is a
     real-arithmetic convenience, not a normative part of the Geohash
     scheme (Wikipedia documents the encode/decode algorithm but not a
     canonical neighbor algorithm); it can disagree by one cell with a
     bit-manipulation-based neighbor implementation exactly on a cell
     boundary due to floating-point rounding. Raises Fail if `s` is not a
     valid geohash (i.e. if `decode s` would return NONE). *)
  val neighbors : string ->
    {n : string, s : string, e : string, w : string,
     ne : string, nw : string, se : string, sw : string}
end

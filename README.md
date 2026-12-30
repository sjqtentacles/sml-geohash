# sml-geohash

[![CI](https://github.com/sjqtentacles/sml-geohash/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-geohash/actions/workflows/ci.yml)

[Geohash](https://en.wikipedia.org/wiki/Geohash) geocoding in pure Standard
ML: interleaved binary bisection of latitude/longitude ranges, packed 5 bits
per character into the geohash base32 alphabet
(`0123456789bcdefghjkmnpqrstuvwxyz`, i.e. digits and lowercase letters minus
`a`, `i`, `l`, `o` -- **not** the RFC 4648 base32 alphabet). Shared prefixes
of a geohash correspond to nested rectangular regions, so geohashes are a
compact, human-typeable spatial index with built-in proximity locality.

No dependencies, no FFI, no threads, no clock, no randomness: the same inputs
always produce the same outputs under **MLton** and **Poly/ML**, including
all real-arithmetic bisection.

This is "variant B" per the sjqtentacles SML playbook: `encode`/`decode`
bisect the `[-90,90]`/`[-180,180]` ranges directly in `real` arithmetic
(no fixed-point/`Word` bit-packing), the more portable, Poly/ML-from-source
friendly approach for a real-arithmetic-heavy library.

## API

```sml
signature GEOHASH =
sig
  (* precision base32 characters (5*precision interleaved bisection bits)
     for {lat,lon}. lat/lon are clamped into range first. precision<=0
     returns "". Raises Domain on NaN. *)
  val encode : {lat : real, lon : real} -> int -> string

  (* The CENTER of the bounding box geohash `s` represents. NONE if `s` is
     empty or has a character outside the geohash alphabet. *)
  val decode : string -> {lat : real, lon : real} option

  (* The same-length geohash next to `s`'s cell; longitude wraps at the
     antimeridian, NONE past a pole. Raises Fail on an invalid geohash. *)
  datatype direction = N | NE | E | SE | S | SW | W | NW
  val neighbor : string -> direction -> string option

  (* The neighbors that exist, clockwise from north: 8, or 5 next to a pole. *)
  val neighborList : string -> string list

  (* All 8 as a record. Next to a pole latitude clamps, so there `n` (or `s`)
     is the input cell itself. Raises Fail on an invalid geohash. *)
  val neighbors : string ->
    {n : string, s : string, e : string, w : string,
     ne : string, nw : string, se : string, sw : string}
end
```

## Example

```sml
val SOME {lat, lon} = Geohash.decode "ezs42"
(* lat = 42.60498046875, lon = -5.60302734375 -- Wikipedia's own worked
   example ("Algorithm and example" section) *)

val hash = Geohash.encode {lat = 48.8584, lon = 2.2945} 8
(* hash = "u09tunqu" -- the Eiffel Tower, 8 characters of precision *)
```

Running [`examples/demo.sml`](examples/demo.sml) with `make example` prints:

```
Geohash "ezs42" (Wikipedia's own worked example):
  decode "ezs42" = {lat=42.604980, lon=-5.603027}

Eiffel Tower (48.8584N, 2.2945E) at increasing precision:
  precision 5: "u09tu" -> {lat=48.845215, lon=2.307129}
  precision 8: "u09tunqu" -> {lat=48.858347, lon=2.294598}
  precision 10: "u09tunquc9" -> {lat=48.858398, lon=2.294496}
  precision 12: "u09tunquc9zh" -> {lat=48.858400, lon=2.294500}

Neighbors of the Eiffel Tower's precision-7 geohash:
  center: "u09tunq"
  n=u09tunw  s=u09tunn  e=u09tunr  w=u09tunm
  ne=u09tunx nw=u09tunt se=u09tunp sw=u09tunj
```

## Build & test

Requires [MLton](http://mlton.org/) and/or [Poly/ML](https://polyml.org/).

```sh
make test        # build + run the suite under MLton
make test-poly   # run the suite under Poly/ML
make all-tests   # both, plus the byte-identical gate
make example     # build + run the demo
make clean
```

## Installing with smlpkg

```sh
smlpkg add github.com/sjqtentacles/sml-geohash
smlpkg sync
```

Reference `lib/github.com/sjqtentacles/sml-geohash/geohash.mlb` from your own
`.mlb` (MLton / MLKit), or feed `sources.mlb` to `tools/polybuild` (Poly/ML).

## Layout

```
sml.pkg                                       smlpkg manifest
Makefile                                      MLton + Poly/ML targets
.github/workflows/ci.yml                      CI: MLton + Poly/ML (variant B)
lib/github.com/sjqtentacles/sml-geohash/
  geohash.sig    GEOHASH signature
  geohash.sml    bisection encode/decode + neighbors
  sources.mlb    ordered source list
  geohash.mlb    public basis
examples/
  demo.sml       "ezs42" + Eiffel Tower + neighbors walkthrough
test/
  harness.sml    shared assertion harness
  test.sml       Wikipedia "ezs42" vectors + round trips + neighbors (74 checks)
  entry.sml / main.sml
tools/polybuild  Poly/ML build wrapper
```

## Tests

74 deterministic checks. The primary vector is
[Wikipedia's own worked example](https://en.wikipedia.org/wiki/Geohash#Algorithm_and_example),
`decode "ezs42"`: the article gives a full bit-by-bit bisection table for
both the longitude and latitude streams, ending in the documented bounding
box lat &isin; [42.583, 42.627], lon &isin; [-5.625, -5.580]. Replaying that
same table to full double precision gives the exact center
(42.60498046875, -5.60302734375, both exact dyadic fractions), checked
against `decode`'s output with a tight epsilon, plus the article's own
3-decimal-place bounding box as a looser sanity check, plus
`encode {lat=42.60498046875, lon=-5.60302734375} 5 = "ezs42"` as the reverse
direction.

Also covered: `encode`/`decode` round trips at precision 5, 8, 10, and 12 for
a fixed coordinate (the Eiffel Tower), each checked against a tolerance
derived from the exact bit-count/range-halving formula (not a fudge factor)
per the article's "Digits and precision in km" table; degenerate precision
(`0`, negative); pole and antimeridian boundaries not raising; malformed
`decode` input (empty string, characters excluded from the geohash alphabet
-- `a`, `i`, `l`, `o` -- uppercase, whitespace); `neighbors`' structural
properties (same length, all 8 distinct from the input) and directional
correctness against an interior point (north/south/east/west of center, with
`ne` combining north+east); and `neighbors` raising on an invalid geohash.

Reals are always compared with an explicit, derived tolerance (`Real.abs`),
never `Real.==`, and formatted with a fixed-decimal formatter using a
leading `-` (never `Real.toString`/SML's `~`) in both the demo and test
failure messages.

Run `make all-tests` to verify identical output under both compilers.

## License

MIT. See [LICENSE](LICENSE).

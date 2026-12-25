#!/usr/bin/env bash
# Re-download the third-party inputs from their pinned commits and compare with the copies in external/.
set -euo pipefail
cd "$(dirname "$0")/.."
T=$(mktemp -d)
A=3def81a2a42666416a4a8041eea6e1bc98bc8e9f; V=409788270f9b46fe8deb95fb849d5ee5e4073d51
for f in multiplication_finite_fields_no_gadgets.npz benchmarks_no_gadgets.npz; do
  curl -sSfL "https://raw.githubusercontent.com/google-deepmind/alphatensor_quantum/$A/decompositions/$f" -o "$T/$f"
  cmp "$T/$f" "external/alphatensor_quantum/$f" && echo "identical: $f"
done
B="https://raw.githubusercontent.com/DanilkaFish/VarTodd/$V/data/init_npy"
curl -sSfL "$B/gf_mult_Vandaele_wo_ancilla/gf2%5E3_320.npy" -o "$T/a"; cmp "$T/a" "external/VarTodd/vandaele_gf2^3_320.npy" && echo "identical: vandaele_gf2^3_320.npy"
curl -sSfL "$B/gf_mult_Vandaele_wo_ancilla/gf2%5E3_310.npy" -o "$T/b"; cmp "$T/b" "external/VarTodd/vandaele_gf2^3_310.npy" && echo "identical: vandaele_gf2^3_310.npy"
curl -sSfL "$B/gf_mult_Khoruzhii_best/gf2%5E3.npy" -o "$T/c"; cmp "$T/c" "external/VarTodd/khoruzhii_gf2^3.npy" && echo "identical: khoruzhii_gf2^3.npy"
rm -rf "$T"

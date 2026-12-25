# Third-party data (unchanged copies)

| file | source | commit | licence |
|---|---|---|---|
| alphatensor_quantum/multiplication_finite_fields_no_gadgets.npz | https://github.com/google-deepmind/alphatensor_quantum, `decompositions/` | 3def81a2a42666416a4a8041eea6e1bc98bc8e9f | Apache-2.0 (LICENSE here) |
| alphatensor_quantum/benchmarks_no_gadgets.npz | same | same | Apache-2.0 |
| VarTodd/vandaele_gf2^3_320.npy | https://github.com/DanilkaFish/VarTodd, `data/init_npy/gf_mult_Vandaele_wo_ancilla/gf2^3_320.npy` | 409788270f9b46fe8deb95fb849d5ee5e4073d51 | MIT (LICENSE here) |
| VarTodd/vandaele_gf2^3_310.npy | same folder, `gf2^3_310.npy` | same | MIT |
| VarTodd/khoruzhii_gf2^3.npy | `data/init_npy/gf_mult_Khoruzhii_best/gf2^3.npy` | same | MIT |

SHA-256:
```
aa951cc2b12c8a397d18326ed177b64e73b4257faefc587c50cf7476e113efb2  alphatensor_quantum/benchmarks_no_gadgets.npz
281de9162aeeacb9316d974e957e3a9810130f328749e2874e1981df7f16528b  alphatensor_quantum/multiplication_finite_fields_no_gadgets.npz
7e14a34dd9b4eebcc2bc7b10976cccf7eb05fc7ad12388067efd56daf249f509  VarTodd/khoruzhii_gf2^3.npy
d4923998093f54e25efdb2de5fb96d5c0744ff3bb89a8abce1554068cd9842a9  VarTodd/vandaele_gf2^3_310.npy
844e51e19005037ffe5ee01f69de899cf2b42398e18c52303042790ad01a9851  VarTodd/vandaele_gf2^3_320.npy
```
`scripts/00_fetch_external.sh` re-downloads them from the pinned commits and compares the hashes.

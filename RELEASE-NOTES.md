# A lower bound of 29/100 for the balance of every finite nonchain

[Zenodo archive for v1.0.0](https://doi.org/10.5281/zenodo.25160573) · [Verifier ZIP from the v1.0.0 tag](https://raw.githubusercontent.com/L-account0/poset-balance-29-100/v1.0.0/Poset-balance-29-100.zip)

Luke · Version 1.0.0

For every finite nonchain, some pair of elements has each of its two relative
orders in more than 29% of the linear extensions. The computer-assisted
proof uses four exact arithmetic certificates. The verifier and the
independent audit use only the Python standard library.

Run from the extracted verifier directory with Python 3.10 or later and
assertions enabled.

```sh
python3 -B verify_poset_029.py
python3 -B audit_poset_029_helpers.py
```

The PDF carries a detached OpenPGP signature. The primary key fingerprint is
`82C665A0F85E0FFA1735B4ECC631F3C6C291455A`.

## SHA-256 for the archived v1.0.0 files

```text
815efd18cea9be90826ac8a0f612424c2e438d150ca7c02b834dd54346443692  audit_poset_029_helpers.py
cf839977bd4a1c8c0209acc51fb237a781b546aba59b73fa434b0874c6eabb35  poset-balance.pdf
874e4f9012802507aa006b55484afd5ec2c23f9857af33aa67a7f5b41e40f88a  poset_exterior_costs.json
30f2c7b298e8fa351c4ca8a925bbdd88233d474ebb55f6237ff3e44b6dabc51e  poset_peak_path_costs.json
2ce5df06b2d32b72a0c2f2f1e6bb2cd081c0cb4a02a7f953de1f02d2bf7fb260  verify_poset_0278.py
ba571ce669e86464de95c9ca1e19ce23adbc4aaa5a8cf5cd1dd71586bd566cf6  verify_poset_02784.py
5ad8ccb724fee40a06a76097f4e3f0658cb7e2d8f7ba0cfe508ff3ee9808b6c0  verify_poset_029.py
034b996820ca155462e25c0025ac7b676b45511554f35a1a40d399fc408b42b6  verify_poset_boundary_drift.py
7ef794bb6f213bc23a7c137c754df85ab55e46742249f57bdcbb5696e62a9a15  verify_poset_exterior.py
a65c1aa087719443c6fab10a7deebea281a9bbdb4d1d4ed8c88d9dceba359e8e  verify_poset_peak_path.py
b536223fc675528eb0172217a9f01da0d080f8f0796ac2ca0cf6d525a5fb508f  verify_poset_peak_ratio.py
0e527338a2dcf24c16626c390f761e6b8f03d4434cb27f2c8970a1c406191569  Poset-balance-29-100.zip
```

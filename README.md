# A lower bound of 29/100 for the balance of every finite nonchain

[Zenodo archive for v1.0.0](https://doi.org/10.5281/zenodo.25160573) · [Verifier ZIP from the v1.0.0 tag](https://raw.githubusercontent.com/L-account0/poset-balance-29-100/v1.0.0/Poset-balance-29-100.zip)

[Paper (PDF)](poset-balance.pdf) · [LaTeX source](poset-balance.tex) · [Verification record](VERIFICATION.txt) · [Arithmetic audit](AUDIT.md)

Let $P$ be a finite partially ordered set that is not a chain, and let $f$ be a uniformly random linear extension. The paper gives a computer-assisted proof that some pair $x,y$ satisfies

$$
\frac{29}{100}<\Pr(f(x)<f(y))<\frac{71}{100}.
$$

The result applies without a cutoff on size or width. The full $1/3$–$2/3$ conjecture remains open.

## Proof outline

Order the elements by expected rank. The displacement of an element is its expected rank minus its position in this order. Under the assumption that every pair has balance at most $29/100$, a boundary argument forces a large displacement. Five consecutive elements starting at a displacement maximum then have a prescribed order relation.

The proof measures displacement at the first element and counts certain adjacencies at the second. An order-polytope estimate connects these two quantities. The four certificates yield the contradiction $1\leq 239449/240000<1$.

| Paper section | Calculation | Verifier |
| --- | --- | --- |
| 3 | Boundary displacement | [Boundary](verify_poset_boundary_drift.py) |
| 4 | Five consecutive elements | [Orders](verify_poset_peak_path.py) and [weights](poset_peak_path_costs.json) |
| 5 | Exterior adjacency | [Adjacency](verify_poset_exterior.py) and [weights](poset_exterior_costs.json) |
| 6–8 | Reversal and adjacency probabilities | [Analytic bounds](verify_poset_peak_ratio.py) |

## Verification

Use Python 3.10 or later with assertions enabled. Both checks use only the standard library and run offline. Keep all files together and run these commands in the extracted directory.

```sh
python3 -B verify_poset_029.py
python3 -B audit_poset_029_helpers.py
```

The [main verifier](verify_poset_029.py) checks the four certificates and prints the exact upper bound. The [arithmetic audit](audit_poset_029_helpers.py) separately evaluates the bounds used from [verify_poset_0278.py](verify_poset_0278.py) and [verify_poset_02784.py](verify_poset_02784.py). Those modules supply functions only. No earlier balance theorem is assumed.

The scripts check finite inequalities with integer and rational arithmetic. The combinatorial reductions and analytic arguments in the paper require mathematical review. The proof has not been formalized in a proof assistant.

To check file integrity on macOS or Linux with `shasum`, run

```sh
shasum -a 256 -c SHA256SUMS
```

## Typesetting

The LaTeX source includes its bibliography. Compile with Tectonic or run XeLaTeX twice. The distributed PDF was built with Tectonic 0.17.0 and a fixed build time. The timestamp is a reproducibility setting.

```sh
SOURCE_DATE_EPOCH=946684800 TZ=UTC tectonic poset-balance.tex
```

## OpenPGP signature

Luke signed the distributed PDF with a detached OpenPGP signature.
Use the same public key distributed with the other preprints. Save it as
`author-key.asc` locally and verify the signature in a temporary keyring.

```sh
verify_dir=$(mktemp -d)
gpg --no-options --batch --homedir "$verify_dir" --dearmor \
  --output "$verify_dir/author-key.gpg" author-key.asc
gpgv --homedir "$verify_dir" --keyring "$verify_dir/author-key.gpg" \
  --status-fd 1 poset-balance.pdf.sig.asc poset-balance.pdf
```

Check the primary fingerprint in the `VALIDSIG` status against
`82C665A0F85E0FFA1735B4ECC631F3C6C291455A`.

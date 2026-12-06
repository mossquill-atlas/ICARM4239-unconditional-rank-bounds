# Replaying the interval

Use little-endian 64-bit Linux, Python 3.12, a C and C++ compiler, Bash, GMP development headers and the packages in requirements.txt. Start with the complete offline release. Allow 16 GiB of free work space and at least 5.5 GiB of available memory. Run the full command from a disposable extracted copy. The verifier writes scratch data beneath the package. No service account or network access is required for verification after dependencies have been installed.

```sh
python -m pip install -r requirements.txt
sha256sum -c SHA256SUMS
bash replay.sh --full
```

The full mode verifies the signed source, 1,453,304 relations, row-operation bindings, dense rank and the half-ideal contractions. It independently regenerates the local projection, prime histograms, Fourier grids, positivity interpolation and code-weight bounds. The shorter command `bash replay.sh` reuses the prior dense-rank and signed half-ideal work. It alone does not reprove all the input arithmetic. Expected full-stage outputs include dense rank 335,904 and ordinary half-ideal evaluation rank 21. Separate measurements are in results.

The official compressed witness has SHA-256 d62fb56857586dde6141cdae86c3bb29791ef30472af81c1e8f614814462d1f0. The numerical gzip member begins at byte offset 2999. The exact decompressed member has SHA-256 6dc7df4e6177beb2d494ad222aa504531108cee1e54bbab9f9568c4d1383e35b. This release ships that member alone under the original attribution licence and checks the decompressed digest. The primary source remains available at the cited DOI. The paper gives the geometric and arithmetic arguments turning the finite witnesses into the interval. [Source archive](https://doi.org/10.5281/zenodo.24706902)

The original resource measurements are in the paper. The local audit repeated the verification procedure in a fresh extraction. See [measured costs](../results/replay_costs.json) for the completed stages. To rebuild the PDF with pseudonymous document properties, run `python paper/build.py` with Tectonic 0.17.0, its TeX bundle and PyMuPDF 1.26.6.

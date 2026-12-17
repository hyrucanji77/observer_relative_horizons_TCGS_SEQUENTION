# Observer-relative horizons and constitutive accessibility in TCGS–SEQUENTION

**Recovering distributed records in de Sitter space**  
Henry Arellano-Peña · Version 3.2 · 17 December 2026

[Read the paper (PDF, 44 pages)](Observer_Relative_Horizons_v3_2.pdf) · [Verification script](verify_horizons.py) · [Expected output](verification_output.txt) · [References](references/References.txt)

Two laboratories release one bit each. When can a single observer determine their parity? A third station that already holds the parity can change the answer while leaving both original light cones unchanged. The paper uses this example to distinguish causal reach, regular physical realization and recovery of a specified answer.

## Reading guide

- **Sections 3 and 9** develop the TCGS–SEQUENTION account of admissible records. The helium-4 example follows a change in the measuring contour through to the available decisions.
- **Sections 4–5** derive the single-receiver criterion in the simply connected flat expanding patch of de Sitter space, including timed releases, substitutions and flagged erasures.
- **Sections 6–7 and Appendix A** study how many constraints certify failure. For simultaneous fault-free releases with at most $k$ sites per distinction, the worst-case size grows as $\Theta(k\delta^{-3})$ for $k\geq 4$ as the fractional reach loss $\delta$ tends to zero. The sharp exponents for pairs and triples remain open in this analysis.
- **Sections 8 and 10** examine frequency cutoffs, return messages and statistical decisions.

## Reproduce the checks

Run the script from the repository root with Python 3.9 or later. It uses the standard library and requires no downloads.

```sh
python3 verify_horizons.py
```

A successful run ends with `All checks passed.` To compare the full output with the archived result, run the following command in a shell with `diff`.

```sh
python3 verify_horizons.py | diff -u verification_output.txt -
```

The checks cover finite decoding instances, geometric supports, certificate bounds, timing, contour windings and the conditional counting argument. The general proofs and their physical assumptions are in the paper. The options `--v1`, `--v2` and `--v31` reproduce earlier sets of checks.

## Supporting material

The [numbered bibliography](references/References.txt) lists all 51 references. Open the [reference guide](references/Reference_Guide.html) locally after downloading the repository to use its links to the enclosed papers and interview passages.

- [Eight TCGS–SEQUENTION papers](references/Framework/)
- [Eight supporting research articles](references/Literature/)
- [Time-coded interview transcript](references/Interview/desitter_susskind.txt) and [original Susskind–Jaimungal interview](https://www.youtube.com/watch?v=2p_Hlm6aCok), reference 3

On systems with GNU Coreutils, run `sha256sum -c SHA256SUMS.txt` at the repository root to verify the files.

## Citation and rights

Arellano-Peña, H. (2026). *Observer-relative horizons and constitutive accessibility in TCGS–SEQUENTION. Recovering distributed records in de Sitter space*. Version 3.2, 17 December 2026.

The article and its original computational supplement are © 2026 Henry Arellano-Peña, distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The supporting papers and interview retain their respective rights and terms.

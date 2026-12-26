# Transition probabilities with the chain law fix the scalars of a Hermitian space

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), version 2.3, in preparation.

This repository holds the paper and the scripts that accompany it:

- `chain_law_hermitian_spaces.tex`: the LaTeX source, a single file with no external figures;
- `chain_law_hermitian_spaces.pdf`: the compiled paper;
- `anc/`: the ancillary scripts and their recorded runs; `anc/README.txt` lists what each script checks and how to run it.
- `sn/`: the same paper in the Springer Nature journal template, generated from the source by `sn/make_sn.py`; `sn/README.md` explains how.

On an anisotropic Hermitian space of finite dimension at least 3 over a division ring with involution, the paper shows that a transition probability with the chain law exists exactly when a ring homomorphism into the real numbers, the complex numbers or the quaternions sends every quotient of values of the form to a positive real number, and that every such transition probability is the Born weight of such a homomorphism. So the chain law selects the classical scalars up to completion, without Gleason's theorem or Solèr's. Under the second set of axioms of Cassinelli and Lahti, the projection postulate implies the chain law, and a model whose propositions are the subspaces of such a space is real, complex or quaternionic quantum mechanics. With the maximum in place of the sum, the maps that obey the chain law are ratios of norms that scale by a non-archimedean absolute value; they need not be symmetric, but their asymmetry is a factor that cancels along every cycle, and the symmetric ones are the absolute values of the quotient whose image under the homomorphism is the Born weight.

The companion paper, *Transition probabilities on orthocomplemented projective planes*, is at [ajhewitt/chain-law-planes](https://github.com/ajhewitt/chain-law-planes) and on Zenodo, [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319); the two papers cite each other.

## Building the PDF

Run `pdflatex chain_law_hermitian_spaces.tex` three times, for the references. The source uses the class `amsart` and the packages `amsmath`, `amssymb`, `amsthm`, `fontenc`, `inputenc`, `lmodern`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Running the checks

The scripts check identities on examples; they do not test the proofs. The scripts need Python 3; `chain_law_examples.py` and `chain_law_additions_check.py` also need SymPy, and `ball_model_check.py` needs NumPy and SymPy. All scripts but `ball_model_check.py` use exact arithmetic. For example:

```
cd anc
python3 -I -B chain_law_symmetry.py
```

Each script ends by reporting whether its checks passed, and the `*_run.txt` files hold the recorded runs. Some scripts also take the option `--mutate`, which alters the claims they check; they must then report failures. `anc/README.txt` names these scripts and gives the command for each run.

## Versions

This is version 2.3, in preparation; the current release is version 2.2. [`CHANGES.md`](CHANGES.md) lists the changes between versions. Each release is archived on Zenodo, where [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266) refers to all versions.

## Licence

The paper and the scripts are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

The class file `sn/sn-jnl.cls` is Springer Nature's and is distributed under the LaTeX Project Public License 1.3c; it is not covered by this licence.

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).

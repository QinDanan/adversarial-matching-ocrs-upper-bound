# Breaking the (3 − √5)/2 Independence Benchmark for Adversarial-Order Matching Polytope OCRS

Explicit graphs give selectability upper bounds below the independence benchmark for adversarial-order online contention resolution schemes for general-graph matchings.

**Manuscript** [Read the paper (PDF)](paper/paper.pdf)  
**Status** Public preprint · **Version** 1.0.1 · 2026-12-08

## Problem and prior work

[Aminian, Niazadeh, and Nuti](https://arxiv.org/abs/2603.21532) attain the independence benchmark for bipartite matchings. This manuscript addresses whether the same selectability is attainable for general simple graphs under adversarial edge arrivals.

## Main result

| Instance | Certified upper bound |
| --- | ---: |
| 244-vertex graph | 0.381964643578 |
| 404-vertex graph | 0.381823127070 |
| Asymptotic family | 0.381653339546 |

**Scope** The bounds are below (3 − √5)/2. They do not determine the optimal selectability constant.

## Reproduce

Run the verifier with Python 3.10 or later. It checks matching-polytope membership, computes the finite bounds with exact rational arithmetic, and certifies the asymptotic bound with outward-rounded interval arithmetic.

```bash
python3 -m pip install -r code/requirements.txt
python3 -W error code/verify_ocrs_matching_world_record.py
```

The script writes `ocrs_matching_certificate.json` in your working directory. Compare it against the [archived certificate](artifacts/ocrs_matching_certificate.json), ignoring the environment field if versions differ.

## Records and versions

- [Zenodo preprint, DOI: 10.5281/zenodo.24969813](https://doi.org/10.5281/zenodo.24969813) · Preferred paper record. The repository PDF matches the deposited file.

## Citation

See [CITATION.cff](CITATION.cff) for citation metadata.

## License

See [LICENSES.md](LICENSES.md) for the manuscript, verification code, and certificate licenses.

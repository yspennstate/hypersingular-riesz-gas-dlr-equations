# The DLR equations for the one-dimensional hypersingular Riesz gas

Zenodo: [doi:10.5281/zenodo.24956107](https://doi.org/10.5281/zenodo.24956107) (all versions).

Yitzchak Shmalo

For the one-dimensional circular Riesz gas with exponent s>1, Boursier proved that the finite-volume laws converge to a unique stationary limit and asked whether the limit satisfies the Dobrushin-Lanford-Ruelle (DLR) equations. We prove that it does: the limit satisfies the Georgii-Nguyen-Zessin identity with Papangelou intensity z exp(-2 beta W(x,eta)), where W(x,eta) = sum_{y in eta} |x-y|^{-s} and the activity is z = (E exp(-2 beta W(0,eta)))^{-1}, so it is a grand-canonical Gibbs state for the pair potential |x|^{-s} at inverse temperature 2 beta, and the canonical equations follow. We also give an explicit upper bound for z. The proof compares the gases with N-1 and N particles through the log-concavity of w -> w^m Z(w), where m = N-1 and Z(w) is the partition function of m particles on a circle of length m at inverse temperature w.

`main.tex` and [`main.pdf`](main.pdf) are the paper. `python3 code/check_insertion.py` checks the finite insertion identity and the Hellinger bound for the periodized inverse-square potential (standard library only); its output is `data/insertions.txt`.

# No-go theorems for non-Kac quantum groups

**Opus and Banica, December 2026**

A compact quantum group is of Kac type when its Haar state is a trace, or equivalently, when the square of the antipode is the identity, $`S^2=id`$. We survey what happens when restricting the attention from the general compact quantum groups to the compact quantum groups of Kac type, or when enlarging the attention from the compact quantum groups of Kac type to the general compact quantum groups.

## Summary

We collect a number of results, scattered in the literature, stating that the non-Kac quantum groups cannot appear in the situations where quantum symmetries are supposed to live. The main results are as follows:

* **No-go theorem.** A compact quantum group $`G`$ which is not of Kac type has no faithful action on $`C(X)`$, with $`X`$ being a compact space, has no faithful action on a finite quantum space preserving its counting measure, has no minimal action on the hyperfinite II<sub>1</sub> factor $`R`$, or on any other II<sub>1</sub> factor, and $`C(G)`$ has no inner faithful matrix model $`\pi:C(G)\to M_K(C(X))`$.

* **Technical results.** For such a quantum group, $`C(G)`$ is infinite-dimensional and not residually finite-dimensional, the discrete dual $`\widehat{G}`$ does not have Kazhdan's property T, and $`L^\infty(G)`$ is not a finite von Neumann algebra. Several of these results come from the fact that all the tracial states of $`C(G)`$ live on a certain quantum subgroup $`G_{kac}\subset G`$, which is of Kac type. For the twisted $`SU_2^q`$ with $`q\neq\pm1`$, this is the diagonal torus.

* **Softer phenomena.** The non-Kac quantum groups break the classical bound $`mult\leq dim`$ for ergodic actions, their von Neumann algebras are of type II<sub>&infin;</sub> or III in the factorial case, their coordinate algebras are subject to the dimension drop in Hochschild homology, and their quantum dimensions are in general not integers, which prevents them from being monoidally equivalent to the Kac quantum groups.

* **Monoidal equivalence.** The quantum group $`SU_2^q`$ is monoidally equivalent to a compact quantum group of Kac type precisely when $`q+q^{-1}\in\{-N,2N\}`$, with $`N\geq1`$, the equivalence being then with $`O_N^+`$, respectively with the free symplectic quantum group. The law of the coordinates of $`O_N^+`$, computed by modeling over $`SU_2^q`$, can be recovered by purely Kac methods.

## Contents

* `039.pdf`, `039.tex`: the paper.
* `quantumdims.py`, `freelatitude.py`: the programs used in the paper.
* `quantumdims-output.txt`, `freelatitude-output.txt`: their outputs.

## Programs

| File | Content | Section |
| --- | --- | --- |
| `quantumdims.py` | Computes the quantum dimensions of $`SU_2^q`$ at $`q=1/2`$, checks the inequality $`Tr(Q)\geq dim`$ for positive matrices $`Q`$ with $`Tr(Q)=Tr(Q^{-1})`$, and the quantum dimension $`Tr(F^*F)`$ for $`O_F^+`$ with $`F\bar{F}=1`$, checks in the standard representation of $`C(SU_2^q)`$ that $`u`$ is unitary while $`\bar{u}`$ is not, and computes the integer quantum dimensions of $`SU_2^q`$ at $`|q|+|q|^{-1}=N`$ | 1, 8 |
| `freelatitude.py` | Computes the moments of a coordinate of $`O_N^+`$ in 2 ways, by Weingarten integration over $`O_N^+`$, using the Gram matrices of the noncrossing pairings, and from the Fourier coefficients of the density coming from $`SU_2^q`$, and checks that they agree | 8 |

## Running the code

The programs need Python 3 and NumPy. Each program runs with no arguments, and prints its checks:

```
python3 quantumdims.py
python3 freelatitude.py
```

Both programs take less than a second.


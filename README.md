# Mean squared gaps in a Sidon sumset

Take a finite Sidon set of integers and list its distinct pair sums in increasing order. How large must the mean squared gap between successive sums be as the size of the set tends to infinity?

The [proof](proof.md) gives a lower bound of 30.58209 for the limit inferior. More precisely, the sum of the squared gaps is divided by the number of pair sums; dividing by the number of gaps has the same limit inferior. [Bendkule, §3](https://aixiv.online/pdf/2612.03871) obtained 28.01216893 by a different certificate. Neither bound answers [Erdős problem 153](https://www.erdosproblems.com/153), which asks whether the mean tends to infinity.

## Reproduce the bound

Run this from the repository directory with Python 3.10 or later. No packages are needed.

```sh
python -I exact6.py six40000.txt
```

The [local checker](local6.py) verifies the finite-state inequalities. The [main checker](exact6.py) then checks the supplied step functions on whole intervals, not just at grid points, and verifies the exact fraction in the proof. [Background](background.md) gives the passage from finite sets to a density and the interval estimates that justify the numerical certificate.

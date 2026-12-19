# Why does the trefoil win even between the sampled points?

An ordinary loop can absorb a twist by coiling up on itself. A trefoil already carries some of that coiling in its shape. The energy calculation asks when the extra length of the trefoil costs less than storing the same twist in a shorter loop.

The [phase diagram](https://github.com/faltz009/whitepapers/blob/main/The%20Shape%20of%20Reality/research/helicity_phase_diagram.py) compares six possibilities. At self-linking 6 the trefoil costs **16.948** in the model’s energy units. The coiled unknot comes second at **21.219**. At zero the unknot wins. The change of winner gives the rule some content.

The comparison below covers **every real value from 4 through 8** with the lengths, writhes and stiffness used in that script. This includes the integer self-linking values and the continuous interpolation used for the energy plot. It also covers the full range of coiling in the competitor model, including values between the samples.

## One inequality

Let h denote the imposed self-linking, w the writhe carried by the shape, and L the length in tube diameters. The model assigns energy

$$
E=L+\eta\frac{(h-w)^2}{L},\qquad \eta=\pi^2/2.
$$

For any real k, completing the square gives

$$
E-\left[\left(1-\frac{k^2}{4\eta}\right)L+k(h-w)\right]
=\frac{\eta}{L}\left(h-w-\frac{kL}{2\eta}\right)^2\ge0.
$$

The trefoil can take L = 15.183 and w = 3.67. Substitution gives an upper bound T(h) on its minimum energy. The other shapes have the following lower bounds, valid for **all** their allowed lengths.

| Competitor | Input from the model | k | Lower bound |
|---|---|---:|---|
| Plain loop or Y | w = 0 | 4 | 4h |
| Coiled unknot | L ≥ 2π + π³w/(π² − 4), w ≥ 0 | 2.95 | 0.559 × 6.28 + 2.95h |
| Figure-eight | L ≥ 20.919, w = 0 | 1 | 0.94 × 20.919 + h |
| T(3,4) | L ≥ 22.026 | 0 | 22.026 |
| T(2,5) | L ≥ 22.480 | 0 | 22.480 |

For the coiled unknot, choose k so the coefficient multiplying w is nonnegative after substituting its length bound. At 2.95 the coefficient is at least 0.559 × 5.28 − 2.95 > 0. Dropping that term gives a lower bound independent of w. The number 2.95 is a convenient slope for the inequality. It changes no physical parameter.

Each lower bound is a straight line. Subtract the upward-curving T(h) and the difference is concave, so its minimum on the interval occurs at an endpoint. At h = 4 the smallest lower bound is 15.31052 while T is below 15.219. At h = 8 the smallest lower bound is 22.026 while T is below 21.277. The margin therefore exceeds **0.09** throughout the interval.

[The arithmetic check](../checks/check_helicity_bound.py) uses exact fractions with 3.1415 < π < 3.1416. It checks the inequalities for the supplied model inputs. The length law for the coiled unknot and the simulated knot dimensions are assumptions of this comparison. The result concerns the six families in the diagram. Selecting the lowest energy and conserving knot type during evolution are distinct physical statements.

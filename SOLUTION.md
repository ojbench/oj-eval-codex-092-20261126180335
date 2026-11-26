# Solution

Each edge contributes its conductance (the reciprocal of its resistance)
to the two diagonal Laplacian entries, and its negative conductance to
the two off-diagonal entries.

Grounding the last node removes the last row and column. Connectivity and
positive resistances make the remaining matrix positive definite. Its
inverse K is computed lazily using Gauss-Jordan elimination.

- Voltage at node i is row i of K multiplied by the ungrounded currents.
- Effective resistance between a and b is K[a,a] + K[b,b] - 2 K[a,b],
  treating entries involving the grounded node as zero.
- Power is the sum over edges of squared voltage difference / resistance.

Construction uses O(m) time and space. The first resistance or voltage
query uses O(n^3) arithmetic operations and O(n^2) additional space.
Later resistance queries take O(1), voltage queries O(n), and power
queries O(n + m). Standard containers own all allocations.

The supplied fraction class is unchanged. Internal rational arithmetic
uses 128-bit integers and cross-cancellation; final values must fit the
supplied fraction class's signed 64-bit representation.

## Local validation

The supplied example produces 9/22, 10/11, and 33/8.
The randomized test checks 250 connected networks against Python exact
fractions, including single-node networks and all node pairs.
Resistance ranges are kept small so answers fit the public fraction type.

```sh
g++ -std=c++14 -O1 -g -fsanitize=address,undefined -I. tests/driver.cpp -o /tmp/network_check
python3 tests/check.py /tmp/network_check
```

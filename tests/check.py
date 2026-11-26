import random
import subprocess
import sys
from fractions import Fraction as F

random.seed(2238)
inputs, expected = [], []
for case in range(250):
    n = random.randint(1, 10)
    edges = [(i, j, F(random.randint(1, 4), random.randint(1, 2)))
             for i in range(n) for j in range(i + 1, n)
             if j == i + 1 or random.random() < 0.4]
    lap = [[F(0) for _ in range(n)] for _ in range(n)]
    for a, b, r in edges:
        lap[a][a] += 1 / r
        lap[b][b] += 1 / r
        lap[a][b] -= 1 / r
        lap[b][a] -= 1 / r
    size = n - 1
    aug = [lap[i][:size] + [F(i == j) for j in range(size)]
           for i in range(size)]
    for k in range(size):
        pivot = aug[k][k]
        aug[k] = [x / pivot for x in aug[k]]
        for i in range(size):
            if i != k:
                factor = aug[i][k]
                aug[i] = [x - factor * y for x, y in zip(aug[i], aug[k])]
    inv = [row[size:] + [F(0)] for row in aug] + [[F(0)] * n]
    current = [F(random.randint(-5, 5)) for _ in range(size)]
    current.append(-sum(current))
    voltage = [F(random.randint(-5, 5), random.randint(1, 4)) for _ in range(n)]
    inputs.append(f"{n} {len(edges)}")
    inputs.extend(f"{a + 1} {b + 1} {r}" for a, b, r in edges)
    inputs.extend([" ".join(map(str, current)), " ".join(map(str, voltage))])
    expected.append(sum((voltage[a] - voltage[b]) ** 2 / r for a, b, r in edges))
    expected.extend(inv[a][a] + inv[b][b] - 2 * inv[a][b]
                    for a in range(n) for b in range(a, n))
    expected.extend(sum(inv[i][j] * current[j] for j in range(size))
                    for i in range(size))
run = subprocess.run([sys.argv[1]], input="\n".join(inputs) + "\n",
                     text=True, capture_output=True, check=True)
actual = [F(x) for x in run.stdout.split()]
assert not run.stderr, run.stderr
assert actual == expected, "Exact rational comparison failed"
print(f"Passed 250 random networks and {len(expected)} exact comparisons.")

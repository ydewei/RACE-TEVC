# LVO constrained multi-objective test suite

This folder contains PlatEMO-compatible MATLAB implementations of LVO1-LVO8.
The original paper names the suite **LYO1-LYO8**; the class names here use
**LVO** exactly as requested.

## Installation

Copy the complete `LVO` folder into a problem directory under PlatEMO, for
example:

```text
PlatEMO/Problems/Multi-objective optimization/LVO/
```

Then refresh the MATLAB path or restart PlatEMO.

## Examples

```matlab
% Three-objective LVO1
platemo('problem',@LVO1,'M',3,'maxFE',100000);

% Five-objective LVO6
platemo('problem',@LVO6,'M',5,'maxFE',200000);
```

Default objective number: `M = 3`.
Default decision-variable numbers follow the paper:

- LVO1, LVO2, LVO5-LVO8: `D = M + 5`
- LVO3, LVO4: `D = M + 9`

## Numerical note

For LVO5-LVO8, beta is -1 and the published formula contains `1/g2`.
The implementation clips `g2` below at `1e-12` solely to prevent MATLAB
from producing NaN/Inf values at the singular point `g2 = 0`.

# PC-14513. Terminal wall speed of strong thermal electroweak bubbles

Scan four drive strengths and two wall widths in a relaxation-time model with imposed local heating. Use a distorted wall profile and both signs of the longitudinal momentum. This diagnoses width sensitivity without solving for the exact scalar profile, hydrodynamics or full collision operator.

In temperature units, integrate a linear relaxation response along particle trajectories with exponential attenuation. Thirty trial speeds from 0.032 to 0.96. Output opposition, kinetic contribution and the first speed crossing the drive (−1 when absent).

The four tasks each cover two control cases with 1024 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.


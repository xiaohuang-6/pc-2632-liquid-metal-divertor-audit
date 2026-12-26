# PC-2632. Stable liquid-metal divertor operation at fusion-plant heat loads

Evolve a one-dimensional dimensionless free-surface and enthalpy budget with field-dependent mobility, latent heat, cooling to a substrate and an evaporation sink. Compare thickness minima, peak temperatures and evaporative loss over imposed loads with and without pulses. This screening experiment has no dimensional operating envelope, material qualification, corrosion or isotope inventory model.

Each control specifies an independent synthetic experiment. Equations, numerical parameters and the replicate distribution appear in the named function in solve.cpp.

The four tasks each cover two control cases with 1024 realizations apiece. The indices a = case % 4 and b = case / 4 select parameters in the implementation. The generator seed is 1000003 × problem number + rep. These exploratory model tests use synthetic inputs. They do not establish observational agreement or replace the full open-problem requirements. Compare replicate means, uncertainty, sensitivity to controls and sample counts. A time guard can reduce the realized counts.

Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve. See run.sbatch for the production invocation. An extra final argument small exercises every control once at reduced cost.


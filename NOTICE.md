# Attribution and release scope

## Lens profiles

The numerical profile data in `evidence/lensfun-panasonic-l-profiles.json` and the Lensfun-derived numerical constants in `scripts/run_lensfun_reference.py` are credited to the **Lensfun database contributors**. These records were selected from [mil-panasonic.xml](https://github.com/lensfun/lensfun/blob/master/data/db/mil-panasonic.xml), source Git blob `1965d4c35172351f1b39279322d3b2b7b194c1e6`, filtered to relevant models and focal lengths, and converted from XML to JSON or numerical tuples.

The selected and transformed data remain available under [Creative Commons Attribution-ShareAlike 3.0 Unported](https://creativecommons.org/licenses/by-sa/3.0/). The MIT license for the original software does not cover these records. The optical projection implementation was written independently.

## External packages

The field simulation uses Python, NumPy and SciPy. Optional plotting uses Pillow and a locally installed CJK font. These are external dependencies. Obtain them separately under their respective licenses. The field simulation includes no dependency binaries, font files, Panasonic firmware, camera software or SDK libraries.

## Data and marks

The examples include simulated observations, abstract geometric parameters, published lens data and numerical parameters for independent research. Results are conditional on these inputs. Panasonic and LUMIX identify the model family under study. This independent project is unaffiliated with the manufacturer.

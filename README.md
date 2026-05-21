# Snake-prey interaction networks 

Scripts used to analyze snake-prey interaction networks across a wide latitudinal gradient.

## Main analyses

- Network size
- Connectance
- Nestedness (NODF2) using null model 2 (Bascompte et al. 2003)
- Complementary specialization metric (H2') using null model 2 (Bascompte et al. 2003)
- Taxonomix diversity index (Delta+)
- Path analysis (structural equation models - SEM)


#### Network Size and Connectance ####

## Description
This script calculates basic structural properties of snake–prey interaction networks, including:

- Number of snake species
- Number of prey species
- Total network size
- Number of realized interactions (links)
- Connectance

Connectance is calculated as:

C = L / (I × J)

where:
- L = number of realized interactions
- I = number of snake species
- J = number of prey species

## Input
A folder containing bipartite interaction matrices in `.csv` format.

Rows = snake species  
Columns = prey species

## Output
A `.csv` file containing:

- Network size
- Number of links
- Connectance

## Main packages
- base R
- dplyr

## Author
Daniela Pinto-Coelho

## Associated study
Latitudinal effect on the structure of snake-prey interaction networks is mediated by snake species richness


#### Nestedness Analysis (NODF2) ####

## Description
This script calculates nestedness (NODF2) for snake–prey interaction networks using the null model 2 proposed by Bascompte et al. (2003).

The workflow includes:

- Detection of duplicated species names
- UTF-8 standardization
- Verification of row/column inconsistencies
- Calculation of observed nestedness
- Generation of null networks
- Calculation of z-scores and relative nestedness

## Input
A folder containing bipartite interaction matrices in `.csv` format.

## Output
The script generates:

- Nestedness values (NODF2)
- Mean null expectation
- Standard deviation
- Relative nestedness
- Z-score
- p-values

It also generates duplicate diagnostic reports.

## Main packages
- bipartite
- plyr
- stringr

## Null model
Bascompte et al. (2003) null model 2.

## Author
Daniela Pinto-Coelho



#### Null Model 2 ####

## Description
This script generates null bipartite interaction matrices following Null Model 2 proposed by Bascompte et al. (2003).

The probability of interaction occurrence is based on row and column marginal totals.

The script ensures:
- No empty rows
- No empty columns
- Preservation of total interaction number

## Input
A bipartite adjacency matrix.

## Output
A list of randomized matrices.

Optional:
- Saving null matrices to disk.

## Arguments

- `mat` : adjacency matrix
- `mat_name` : matrix name
- `write` : save matrices to files
- `R` : number of randomized matrices

## References
Bascompte et al. (2003)

## Author
Lucas Paoliello de Medeiros



#### Network Specialization (H2') ####

## Description
This script calculates complementary specialization (H2') at the network level for snake–prey interaction networks.

H2' measures network specialization relative to resource availability and niche overlap among interacting species.

The script compares observed H2' values with expectations generated using Null Model 2.

## Workflow
- Read interaction matrices
- Calculate observed H2'
- Generate null networks
- Calculate null expectations
- Compute z-scores and confidence intervals

## Output
A summary table containing:
- Observed H2'
- Mean null H2'
- Standard deviation
- Z-score
- Quantiles
- Upper and lower p-values

## Main packages
- bipartite
- dplyr
- purrr
- tibble

## Null model
Bascompte et al. (2003) null model 2.

## Author
Daniela Pinto-Coelho



#### Taxonomic Diversity Index ####

## Description
This script calculates taxonomic diversity and taxonomic distinctness indices (Delta+) for snake assemblages associated with ecological interaction networks.

The workflow includes:

- Taxonomic data cleaning
- Duplicate detection
- Detection of spelling inconsistencies
- Taxonomic hierarchy organization
- Taxonomic distance calculation
- Taxonomic diversity estimation

## Taxonomic levels
- Species
- Genus
- Subfamily
- Family
- Superfamily
- Suborder

## Analyses
The script calculates:
- Taxonomic distances
- Taxonomic distinctness (Delta+)
- Dendrogram visualization

## Input
Taxonomic classification table in `.csv` format.

## Output
- Taxonomic diversity indices
- Dendrograms
- Summary tables

## Main packages
- vegan
- dplyr
- fuzzyjoin
- janitor
- stringr

## References
Clarke & Warwick (1998, 2001)

## Author
Daniela Pinto-Coelho



#### Path Analysis (Spatial Structural Equation Modeling - SEM) ####

## Description
This script performs path analysis (piecewise structural equation modeling) to investigate the indirect effects of latitude on snake–prey network structure.

The workflow includes:

- Spatial autocorrelation tests (Moran's I)
- Spatial neighborhood definition
- GLS models with spatial correlation structures
- Piecewise SEM
- Path coefficient estimation
- Path diagram visualization

## Variables analyzed
- Snake richness
- Connectance
- Nestedness
- Modularity
- Complementary specialization (H2')
- Taxonomic diversity of snakes
- Body size variation (among snakes)

## Spatial correction
Spatial autocorrelation is modeled using GLS with:
- Exponential
- Gaussian
- Spherical
- Rational quadratic structures

## Output
- Moran's I statistics
- SEM coefficients
- Standardized path coefficients
- Path diagrams

## Main packages
- piecewiseSEM
- nlme
- sf
- spdep
- ggplot2

## Author
Daniela Pinto-Coelho


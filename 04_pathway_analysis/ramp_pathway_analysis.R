# Script to perform pathway analysis using the RaMP database and associated package
# Requires setup of the RaMP database as per the instructions https://github.com/ncats/RaMP-DB/

# Load the package
library(RaMP)

# Set up your connection to the RaMP2.0 database:
pkg.globals <- setConnectionToRaMP(dbname="ramp",username="root",conpass="",host = "localhost")

# Perform a Fisher's exact test to see which pathways are enriched for
# the metabolites of interest


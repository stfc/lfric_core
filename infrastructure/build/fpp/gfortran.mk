##############################################################################
# (c) Crown copyright 2026 Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
##############################################################################
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot Enterprise (Claude Opus 5.5); PR #514.
#
# Settings for using gfortran as preprocessor.
#
# Preprocess only (-E) to stdout. -P suppresses compiler line markers
#
FPPFLAGS += -E -P

# Force free-form Fortran preprocessing, even for the nonstandard .X90
# extension. -Tf must immediately precede the input filename.
#
FPP_INPUT_FLAGS ?= -x f95-cpp-input

# Enables OpenMP, defining _OPENMP.
#
FPP_OPENMP_FLAGS = -fopenmp

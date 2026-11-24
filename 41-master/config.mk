# Copyright (C) Praveen Kumar Kolluru <praveen@jncasr.ac.in> 
# All Rights Reserved
# Unauthorized copying of this file, via any medium is strictly prohibited
# Proprietary and confidential

CXX       := /opt/apps/mpi/openmpi/1.10.1/gcc/4.8.2/bin/mpiCC
OPTIM     := -O3
SIMD      := -mavx -DAVX
CXXFLAGS  := $(OPTIM) $(SIMD)


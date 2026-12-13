# Linux / WSL / macOS builds of VortexLab.
#   make        GPU version (needs the CUDA Toolkit)  -> ./VL
#   make cpu    CPU version, all cores via OpenMP     -> ./VL-cpu
# On Windows use build.bat instead.

NVCC ?= nvcc
CXX  ?= g++
SRC  := src/vl.cu
HDRS := $(wildcard src/*.h)

VL: $(SRC) $(HDRS)
	$(NVCC) -O3 -std=c++17 --extended-lambda -arch=native -o $@ $(SRC) -lcufft

cpu: VL-cpu
VL-cpu: $(SRC) $(HDRS)
	$(CXX) -O3 -march=native -std=c++17 -fopenmp -x c++ -o $@ $(SRC)

clean:
	rm -f VL VL-cpu VL.exe

.PHONY: cpu clean

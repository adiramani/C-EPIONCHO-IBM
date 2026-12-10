SRC = $(wildcard epioncho_ibm/*.cpp)
BIN_DIR ?= .
BIN_NAME ?= c-epioncho-ibm
EXE = ""
LDFLAGS = ""

ifeq ($(OS),Windows_NT)
    PLATFORM ?= windows
else ifeq ($(shell uname -s),Linux)
    PLATFORM ?= linux
else
    PLATFORM ?= macos
endif

# OSNAME := $(shell uname -s)

# ifeq ($(OSNAME),Linux)
#     PLATFORM ?= linux
# else
#     PLATFORM ?= macos
# endif

ifeq ($(PLATFORM),windows)
    # MSYS2 / MinGW-w64 g++, run from an MSYS2 shell
    EXE = .exe
    CXX = g++
    CXXFLAGS = -std=c++17 -O3 -march=native -fopenmp -flto=auto -Ivendor
    DEBUG_FLAGS = -std=c++17 -g -Wall -Wextra -fopenmp -Ivendor
endif

ifeq ($(PLATFORM),macos)
    CXX = /opt/homebrew/opt/llvm/bin/clang++
    SDK := $(shell xcrun --show-sdk-path)
    CXXFLAGS = -std=c++17 -O3 -march=native -fopenmp -isysroot $(SDK) -flto=auto -Ivendor
    LDFLAGS = "-L/opt/homebrew/opt/llvm/lib"
    DEBUG_FLAGS = -std=c++17 -g -pg -Wall -Wextra -fopenmp -isysroot $(SDK)
endif

# Note: this linux branch is configured primarily for Imperial's cluster, so may fail in other linux systems
ifeq ($(PLATFORM),linux)
    CXX = g++
    
    CPU_MODEL := $(shell grep "model name" /proc/cpuinfo | head -1 | grep -o "EPYC\|Xeon")
    ifeq ($(CPU_MODEL),Xeon)
        # Ice Lake Xeon
        MARCH_FLAG = -march=icelake-server
    else ifeq ($(CPU_MODEL),EPYC)
        # AMD EPYC (assume Zen3 for 7742)
        MARCH_FLAG = -march=znver3
    else
        # Fallback
        MARCH_FLAG = -march=native
    endif

    CXXFLAGS = -std=c++17 -O3 $(MARCH_FLAG) -fopenmp -flto=auto -Ivendor
    DEBUG_FLAGS = -std=c++17 -g -Wall -Wextra -fopenmp

	GCC_MODULE := GCC/15.2.0

    SHELL := /bin/bash
    .SHELLFLAGS := -ec
    $(shell module load $(GCC_MODULE))
endif

BIN = $(BIN_DIR)/$(BIN_NAME)$(EXE)
DEBUG_BIN = $(BIN_DIR)/$(BIN_NAME)-debug$(EXE)

all: $(BIN)

$(BIN): $(SRC)
	mkdir -p $(BIN_DIR)
	$(CXX) $(LDFLAGS) $(CXXFLAGS) $^ -o $@

debug:
	mkdir -p $(BIN_DIR)
	$(CXX) $(DEBUG_FLAGS) $(LDFLAGS) $(CXXFLAGS) $(SRC) -o $(DEBUG_BIN)

clean:
	rm -f $(BIN) $(DEBUG_BIN)

.PHONY: all debug clean

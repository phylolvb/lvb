# LVB
#
# (c) Copyright 2003-2012 by Daniel Barker.
# (c) Copyright 2013, 2014 by Daniel Barker and Maximilian Strobl.
# (c) Copyright 2014 by Daniel Barker, Miguel Pinheiro and Maximilian Strobl.
# (c) Copyright 2015 by Daniel Barker, Miguel Pinheiro, Maximilian Strobl
# and Chris Wood.
# (c) Copyright 2019 by Daniel Barker, Miguel Pinheiro, Joseph Guscott,
# Fernando Guntoro, Maximilian Strobl and Chris Wood.
# (c) Copyright 2022 by Joseph Guscott, Daniel Barker, Miguel Pinheiro,
# Chang Sik Kim, Fernando Guntoro, Maximilian Strobl, Chris Wood
# and Martyn Winn.
# (c) Copyright 2023 by Joseph Guscott and Daniel Barker.
# (c) Copyright 2022 by Joseph Guscott and Daniel Barker.
# (c) Copyright 2023 by Joseph Guscott and Daniel Barker.
#
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
# this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
# this list of conditions and the following disclaimer in the documentation
# and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its contributors
# may be used to endorse or promote products derived from this software without
# specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Makefile - makefile for LVB

# Requires GNU make
# Requires Perl for the test suite and pod2html for documentation targets.
#
# Source and header edits trigger incremental rebuilds.
# Run make clean before switching compilers or build flags.
#
# On Intel macOS, install GCC with Homebrew first: brew install gcc
# On Linux, the default compiler is g++.
#
# Build with make and run the test suite with make test.
# Set CXX to select a different compiler.
#
# Directories
TEST_DIR = ./test/src
DOCS_PROG_DIR = ./docs_programmer
LVB_SRC_DIR = ./src
#LVB_READ_FILE_DIR = ./LVB_READ_FILES/src

### define compilers and compiler options
ifneq ($(filter default undefined,$(origin CXX)),)
ifeq ($(shell uname -s),Darwin)
GCC_PREFIX := $(shell brew --prefix gcc 2>/dev/null)
HOMEBREW_CXX := $(firstword $(wildcard $(addsuffix /bin/g++-[0-9]*,$(GCC_PREFIX))))
CXX = $(or $(HOMEBREW_CXX),$(error Install Homebrew GCC with 'brew install gcc' or set CXX to an OpenMP-capable C++ compiler))
else
CXX = g++
endif
endif
CXXFLAGS ?= -O3
OPENMP_FLAGS ?= -fopenmp
LVB_CXXFLAGS = -std=c++11 $(OPENMP_FLAGS)
AR ?= ar

# System-dependent macros for Linux and macOS
LM = -lm
RANLIB = ranlib
EXE =
OBJ = o
LIB_EXT = a

# The legacy .c sources also use C++ headers and types.
%.$(OBJ) : %.c Makefile
	$(CXX) $(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) $(LVB_CXXFLAGS) -MMD -MP -x c++ -c $< -o $@

%.$(OBJ) : %.cpp Makefile
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) $(LVB_CXXFLAGS) -MMD -MP -c $< -o $@

# LVB library
LVB_LIB = libLVB.$(LIB_EXT)
LIBS += $(LVB_LIB)
LVB_PROG = lvb$(EXE)

# Object files that will go into the LVB library

# C files

LVB_LIB_OBJS = $(LVB_SRC_DIR)/Admin.$(OBJ) \
               $(LVB_SRC_DIR)/Cleanup.$(OBJ) \
			   $(LVB_SRC_DIR)/Clock.$(OBJ) \
               $(LVB_SRC_DIR)/DataOperations.$(OBJ) \
               $(LVB_SRC_DIR)/Error.$(OBJ) \
               $(LVB_SRC_DIR)/FileOperations.$(OBJ) \
			   $(LVB_SRC_DIR)/LogFile.$(OBJ) \
               $(LVB_SRC_DIR)/MemoryOperations.$(OBJ) \
               $(LVB_SRC_DIR)/MyMaths.$(OBJ) \
               $(LVB_SRC_DIR)/RandomNumberGenerator.$(OBJ) \
               $(LVB_SRC_DIR)/TreeEvaluation.$(OBJ) \
			   $(LVB_SRC_DIR)/SearchParameters.$(OBJ) \
               $(LVB_SRC_DIR)/Solve.$(OBJ) \
               $(LVB_SRC_DIR)/Sops.$(OBJ) \
			   $(LVB_SRC_DIR)/StartingTemperature.$(OBJ) \
			   $(LVB_SRC_DIR)/Treestack.$(OBJ) \
               $(LVB_SRC_DIR)/TreeOperations.$(OBJ) \
               $(LVB_SRC_DIR)/Wrapper.$(OBJ)

# C++ files

LVB_READ_FILE_OBJS = 	$(LVB_SRC_DIR)/CommandLineParser.$(OBJ) \
						$(LVB_SRC_DIR)/Hash.$(OBJ) \
						$(LVB_SRC_DIR)/MSAInput.$(OBJ) \
						$(LVB_SRC_DIR)/Print.$(OBJ) \
						$(LVB_SRC_DIR)/Verbose.$(OBJ)
						

# Object files that are used directly and will not go into the library

LVB_PROG_OBJS = $(LVB_SRC_DIR)/Main.$(OBJ)
LVB_DEPS = $(LVB_LIB_OBJS:.$(OBJ)=.d) $(LVB_READ_FILE_OBJS:.$(OBJ)=.d) $(LVB_PROG_OBJS:.$(OBJ)=.d)

# Documentation files

# TEST_MANUAL = $(DOCS_PROG_DIR)/go.html

# All documentation files

DOCS = $(DOCS_PROGRAMMER) \
       $(TEST_MANUAL) \
       $(LVB_MANUAL)

# Default rule for documentation files (not suitable for user's
# documentation files, which are derived from *.pod not *.c, or for
# go.html, which is derived from a different directory)

%.html : $(LVB_LIB)
	pod2html $(notdir $*).c > $@

.PHONY: all test tests clean

all : $(LVB_PROG) $(DOCS)

#$(LVB_MANUAL) : LVBManual.odt
#	soffice --headless --convert-to pdf:writer_pdf_Export LVBManual.odt

$(LVB_PROG) : $(LVB_LIB) $(LVB_PROG_OBJS) $(LVB_READ_FILE_OBJS)
	$(CXX) $(CFLAGS) $(CXXFLAGS) $(OPENMP_FLAGS) $(LDFLAGS) -o $@ $(LVB_PROG_OBJS) $(LVB_READ_FILE_OBJS) $(LIBS) $(LM)

$(LVB_LIB) : $(LVB_LIB_OBJS)
	$(AR) rc $@ $^
	$(RANLIB) $@

# If the main test script has changed, we should run the tests
$(TEST_MANUAL) : $(TEST_DIR)/COMMON/go
	pod2html $< >$@

test : $(LVB_PROG)
	cd $(TEST_DIR)/COMMON && env \
		LVB_EXECUTABLE="$(CURDIR)/$(LVB_PROG)" \
		LVB_LIBRARY="$(CURDIR)/$(LVB_LIB)" \
		LVB_OTHERLIBS="$(LM)" LVB_HEADER_PATH=".." \
		GPLUSPLUS="$(CXX)" LINKERCPLUSPLUS="$(CXX)" \
		CFLAGS="$(CPPFLAGS) $(CFLAGS) $(CXXFLAGS) $(LVB_CXXFLAGS)" ./go

tests : test	# allow 'make tests' as synonym for 'make test'

# make clean to remove files generated by a previous make, leaving
# source files
clean :
	rm -f $(LVB_PROG) \
	$(TEST_DIR)/COMMON/test_lib*/*.o \
	$(TEST_DIR)/COMMON/test_lib*/testprog.exe \
	pod2htmd.tmp \
	pod2htmi.tmp \
	$(LVB_LIB) \
	$(LVB_LIB_OBJS) \
	$(LVB_READ_FILE_OBJS) \
	$(LVB_PROG_OBJS) \
	$(LVB_DEPS) \
	$(DOCS)

-include $(LVB_DEPS)

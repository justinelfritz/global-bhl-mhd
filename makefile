# ==========================================
# Makefile for Delta-type SyXB MHD Solver
# Structure: ./Makefile, ./src/*.f90, ./obj/*.o
# ==========================================

FC = gfortran
FFLAGS = -O3 -fbacktrace -Wall -Wextra -J$(OBJ_DIR) -I$(OBJ_DIR)

# Directories
SRC_DIR = src
OBJ_DIR = obj
TARGET = mhd_solver

# Source files (just the names)
SRCS_NAMES = mhd_constants.f90 \
             spherical_harmonics.f90 \
             hll_solver.f90 \
             boundary_conditions.f90 \
             io_output.f90 \
             main.f90

# Full paths for Sources and Objects
SRCS = $(addprefix $(SRC_DIR)/, $(SRCS_NAMES))
OBJS = $(addprefix $(OBJ_DIR)/, $(SRCS_NAMES:.f90=.o))

# 1. Default Rule
all: $(OBJ_DIR) $(TARGET)

# 2. Create the object directory if it doesn't exist
$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# 3. Linking Step
$(TARGET): $(OBJS)
	$(FC) $(FFLAGS) -o $(TARGET) $(OBJS)
	@echo "Build complete: $(TARGET)"

# 4. Compilation Step (Pattern Rule)
# This tells make: to create obj/%.o, look at src/%.f90
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.f90
	$(FC) $(FFLAGS) -c $< -o $@

# 5. Explicit Dependencies (Now with Directory Prefixes)
$(OBJ_DIR)/main.o: $(SRC_DIR)/main.f90 $(OBJ_DIR)/mhd_constants.o $(OBJ_DIR)/spherical_harmonics.o $(OBJ_DIR)/hll_solver.o $(OBJ_DIR)/io_output.o
$(OBJ_DIR)/hll_solver.o: $(SRC_DIR)/hll_solver.f90 $(OBJ_DIR)/mhd_constants.o
$(OBJ_DIR)/boundary_conditions.o: $(SRC_DIR)/boundary_conditions.f90 $(OBJ_DIR)/mhd_constants.o $(OBJ_DIR)/spherical_harmonics.o
$(OBJ_DIR)/io_output.o: $(SRC_DIR)/io_output.f90 $(OBJ_DIR)/mhd_constants.o

# 6. Utility Rules
.PHONY: clean run

clean:
	rm -rf $(OBJ_DIR) $(TARGET)
	rm -f *.mod src/*.mod
	@echo "Cleaned build artifacts."

run: $(TARGET)
	./$(TARGET)
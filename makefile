# Compiler
CXX = g++
CXXFLAGS = -Iinclude -Iexternal/imgui -O2 -Wall -std=c++17
LDFLAGS = -lGL -lGLEW -lglfw

# Build folder
BUILD = build

# Project sources
SRC = src/main.cpp src/shader.cpp src/gl_debug.cpp

# ImGui core
IMGUI_SRC = \
    external/imgui/imgui.cpp \
    external/imgui/imgui_draw.cpp \
    external/imgui/imgui_tables.cpp \
    external/imgui/imgui_widgets.cpp

# ImGui backends
IMGUI_BACKEND_SRC = \
    external/imgui/backends/imgui_impl_glfw.cpp \
    external/imgui/backends/imgui_impl_opengl3.cpp

# Object files
OBJ = \
    $(patsubst src/%.cpp,$(BUILD)/%.o,$(SRC)) \
    $(patsubst external/imgui/%.cpp,$(BUILD)/imgui_%.o,$(IMGUI_SRC)) \
    $(patsubst external/imgui/backends/%.cpp,$(BUILD)/imgui_backend_%.o,$(IMGUI_BACKEND_SRC))
# Executable
TARGET = my_app

# Default target
all: $(TARGET)

# Link executable
$(TARGET): $(OBJ)
	$(CXX) $(OBJ) $(LDFLAGS) -o $@

# Compile project source files
$(BUILD)/%.o: src/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILD)/imgui_%.o: external/imgui/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@

$(BUILD)/imgui_backend_%.o: external/imgui/backends/%.cpp
	@mkdir -p $(dir $@)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Create build folder if missing
$(BUILD):
	mkdir -p $(BUILD)

# Clean everything
clean:
	rm -rf $(BUILD)/*
	rm -f $(TARGET)

.PHONY: all clean
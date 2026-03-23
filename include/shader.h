#ifndef SHADER_H
#define SHADER_H

#include <string>

// Simple struct to hold vertex + fragment shader source
struct ShaderProgramSource {
    std::string VertexSource;
    std::string FragmentSource;
};

// Loads a shader file with #shader vertex / fragment sections
ShaderProgramSource ParseShader(const std::string& filepath);

// Compiles a single shader (vertex or fragment)
unsigned int CompileShader(unsigned int type, const std::string& source);

// Creates a shader program from vertex + fragment source
unsigned int CreateShader(const std::string& vertexShader, const std::string& fragmentShader);

#endif // SHADER_H
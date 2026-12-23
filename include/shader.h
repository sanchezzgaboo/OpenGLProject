#ifndef SHADER_H
#define SHADER_H

#include <string>

// Simple struct to hold vertex + fragment shader source
struct ShaderProgramSource {
    std::string VertexSource;
    std::string FragmentSource;
};

// Separates a text with #shader vertex / fragment sections
ShaderProgramSource ParseShader(const std::string& text);

// Replaces every line that contains only marker
std::string InsertCode(std::string text, const std::string& marker, const std::string& code);

// Compiles a single shader (vertex or fragment). Returns 0 and writes the error if it fails
unsigned int CompileShader(unsigned int type, const std::string& source, std::string& error);

// Creates a shader program from vertex + fragment source. Returns 0 and writes the error if it fails
unsigned int CreateShader(const ShaderProgramSource& source, std::string& error);

#endif // SHADER_H

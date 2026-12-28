#ifndef SHADER_H
#define SHADER_H

// The programs of the graphics card, from the files of res/shaders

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

// Creates a shader program from vertex + fragment source. Returns 0 and writes the error if it fails
unsigned int CreateShader(const ShaderProgramSource& source, std::string& error);

// The same in two parts, so the driver can compile in other threads between them
unsigned int StartShader(const ShaderProgramSource& source);
bool FinishShader(unsigned int& program, std::string& error);   // false and 0 if it fails

#endif // SHADER_H

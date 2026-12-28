// Reads a file with #shader sections, compiles it, and sends it its values
#include "render/shader.h"

#include <glad/gl.h>
#include <sstream>
#include <vector>

ShaderProgramSource ParseShader(const std::string& text) {
    std::istringstream stream(text);
    std::string line;
    std::stringstream ss[2]; // 0 = vertex, 1 = fragment

    enum class ShaderType { NONE = -1, VERTEX = 0, FRAGMENT = 1 };
    ShaderType type = ShaderType::NONE;

    while (getline(stream, line)) {
        if (line.find("#shader") != std::string::npos) {
            if (line.find("vertex") != std::string::npos) type = ShaderType::VERTEX;
            else if (line.find("fragment") != std::string::npos) type = ShaderType::FRAGMENT;
        } else {
            if (type != ShaderType::NONE)
                ss[static_cast<int>(type)] << line << '\n';
        }
    }

    return { ss[0].str(), ss[1].str() };
}

std::string InsertCode(std::string text, const std::string& marker, const std::string& code) {
    for (size_t p = 0; (p = text.find("\n" + marker, p)) != std::string::npos; p += code.size())
        text.replace(p + 1, marker.size(), code);
    return text;
}

unsigned int StartShader(const ShaderProgramSource& source) {
    const unsigned int program = glCreateProgram();
    const std::pair<unsigned int, const std::string*> parts[] = {{GL_VERTEX_SHADER, &source.VertexSource}, {GL_FRAGMENT_SHADER, &source.FragmentSource}};
    for (const auto& [type, text] : parts) {
        const unsigned int id = glCreateShader(type);
        const char* src = text->c_str();
        glShaderSource(id, 1, &src, nullptr);
        glCompileShader(id);
        glAttachShader(program, id);
        glDeleteShader(id);              // it stays until the program is deleted
    }
    glLinkProgram(program);
    return program;
}

bool FinishShader(unsigned int& program, std::string& error) {
    int linked;
    glGetProgramiv(program, GL_LINK_STATUS, &linked);
    if (linked == GL_TRUE) return true;
    unsigned int shaders[2];
    int count = 0;
    glGetAttachedShaders(program, 2, &count, shaders);
    char message[2048] = "";
    for (int i = 0; i < count && error.empty(); i++) {
        int compiled, type;
        glGetShaderiv(shaders[i], GL_COMPILE_STATUS, &compiled);
        if (compiled == GL_TRUE) continue;
        glGetShaderiv(shaders[i], GL_SHADER_TYPE, &type);
        glGetShaderInfoLog(shaders[i], sizeof message, nullptr, message);
        error = std::string(type == GL_VERTEX_SHADER ? "Vertex" : "Fragment") + " shader: " + message;
    }
    if (error.empty()) {
        glGetProgramInfoLog(program, sizeof message, nullptr, message);
        error = std::string("Link: ") + message;
    }
    glDeleteProgram(program);
    program = 0;
    return false;
}

unsigned int CreateShader(const ShaderProgramSource& source, std::string& error) {
    unsigned int program = StartShader(source);
    FinishShader(program, error);
    return program;
}

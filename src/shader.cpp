#include "shader.h"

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

unsigned int CompileShader(unsigned int type, const std::string& source, std::string& error) {
    unsigned int id = glCreateShader(type);
    const char* src = source.c_str();
    glShaderSource(id, 1, &src, nullptr);
    glCompileShader(id);

    int result;
    glGetShaderiv(id, GL_COMPILE_STATUS, &result);
    if (result == GL_FALSE) {
        int length = 0;
        glGetShaderiv(id, GL_INFO_LOG_LENGTH, &length);
        std::vector<char> message(length + 1);
        glGetShaderInfoLog(id, length, &length, message.data());
        error = std::string(type == GL_VERTEX_SHADER ? "Vertex" : "Fragment") + " shader: " + message.data();
        glDeleteShader(id);
        return 0;
    }
    return id;
}

unsigned int CreateShader(const ShaderProgramSource& source, std::string& error) {
    unsigned int vs = CompileShader(GL_VERTEX_SHADER, source.VertexSource, error);
    if (vs == 0) return 0;
    unsigned int fs = CompileShader(GL_FRAGMENT_SHADER, source.FragmentSource, error);
    if (fs == 0) { glDeleteShader(vs); return 0; }

    unsigned int program = glCreateProgram();
    glAttachShader(program, vs);
    glAttachShader(program, fs);
    glLinkProgram(program);
    glDeleteShader(vs);
    glDeleteShader(fs);

    int linked;
    glGetProgramiv(program, GL_LINK_STATUS, &linked);
    if (linked == GL_FALSE) {
        char message[1024] = "";
        glGetProgramInfoLog(program, sizeof message, nullptr, message);
        error = std::string("Link: ") + message;
        glDeleteProgram(program);
        return 0;
    }
    return program;
}

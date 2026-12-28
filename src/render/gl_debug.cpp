#include "render/gl_debug.h"

// Clears all previous OpenGL errors
void GLClearError() {
    while (glGetError() != GL_NO_ERROR);
}

// Checks if any OpenGL error occurred and prints it
bool GLLogCall() {
    bool noError = true;
    while (GLenum error = glGetError()) {
        std::cerr << "[OpenGL Error] (" << error << ")" << std::endl;
        noError = false;
    }
    return noError;
}
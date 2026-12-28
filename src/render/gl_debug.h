#ifndef GL_DEBUG_H
#define GL_DEBUG_H

// Checks each call to OpenGL when the program is built as Debug

#include <cstdlib>
#include <iostream>
#include <glad/gl.h>

// Assert macro: stops program if condition is false
#define ASSERT(x) \
    do { \
        if (!(x)) { \
            std::cerr << "Assertion failed: " << #x \
                      << ", file " << __FILE__ \
                      << ", line " << __LINE__ << std::endl; \
            std::abort(); \
        } \
    } while(0)

// GLCall macro: clears errors, executes x, asserts that no errors occurred.
// Asking for errors is slow, so the released program only executes x.
#ifdef NDEBUG
#define GLCall(x) x
#else
#define GLCall(x) GLClearError(); \
    x; \
    ASSERT(GLLogCall())
#endif

void GLClearError();
bool GLLogCall();

#endif // GL_DEBUG_H

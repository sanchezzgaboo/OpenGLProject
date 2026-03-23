#ifndef GL_DEBUG_H
#define GL_DEBUG_H

#include <iostream>
#include <GL/glew.h>

// Assert macro: stops program if condition is false
#define ASSERT(x) \
    do { \
        if (!(x)) { \
            std::cerr << "Assertion failed: " << #x \
                      << ", file " << __FILE__ \
                      << ", line " << __LINE__ << std::endl; \
            __builtin_trap(); \
        } \
    } while(0)

// GLCall macro: clears errors, executes x, asserts that no errors occurred
#define GLCall(x) GLClearError(); \
    x; \
    ASSERT(GLLogCall())

// Function declarations
void GLClearError();
bool GLLogCall();

#endif // GL_DEBUG_H
#include <GL/glew.h>
#include <GLFW/glfw3.h>

#include <glm/glm.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/gtc/type_ptr.hpp>

#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>



#include "imgui.h"
#include "backends/imgui_impl_glfw.h"
#include "backends/imgui_impl_opengl3.h"


#include "gl_debug.h"
#include "shader.h"

//-----------------CONSTANTS-----------------------//
const int GRID_SIZE = 20;
static float color1[4] = {1.0f,1.0f,1.0f,1.0f};
static float color2[4] = {1.0f,1.0f,1.0f,1.0f};

float yaw = 45.0f;
float pitch = 35.0f;
float distance = 30.0f;

float zoom2D = 1.0f;
glm::vec2 pan2D = glm::vec2(0.0f, 0.0f);
bool panning = false;

bool is2D = false;
bool playBox = true;


double lastX = 0;
double lastY = 0;

bool rotating = false;

/*
#define ASSERT(x) \
    do { \
        if (!(x)) { \
            fprintf(stderr, "Assertion failed: %s, file %s, line %d\n", #x, __FILE__, __LINE__); \
            __builtin_trap(); \
        } \
    } while(0)
#define GLCall(x) GLClearError();\
    x;\
    ASSERT(GLLogCall())


static void GLClearError(){
    while(glGetError() != GL_NO_ERROR);
}
static bool GLLogCall(){
    while(GLenum error = glGetError())
    {
        std::cerr << "[OpenGL Error] (" << error << "): " << std::endl;
        return false;
    }
    return true;
}*/
/*
struct ShaderProgramSource
{
    std::string VertexSource;
    std::string FragmentSource;
};

static ShaderProgramSource ParseShader(const std::string& filepath){ //Load from basic.shader
    std::ifstream stream(filepath);
    std::string line;
    std::stringstream ss[2]; //Size 2 for vertex and fragment shader

    enum class ShaderType
    {
        NONE = -1, VERTEX = 0, FRAGMENT = 1
    };
    ShaderType type = ShaderType::NONE;
    while (getline(stream, line))
    {
        if(line.find("#shader") != std::string::npos)
        {
            if(line.find("vertex") != std::string::npos)
            {
                //Parse vertex shader
                type = ShaderType::VERTEX;
            }
            else if(line.find("fragment") != std::string::npos)
            {
                //Parse fragment shader
                type = ShaderType::FRAGMENT;
            }
        }
        else
        {
            ss[static_cast<int>(type)] << line << '\n';
        }
    }

    return { ss[0].str(), ss[1].str() };
}

static unsigned int CompileShader(unsigned int type, const std::string& source)
{
    unsigned int id = glCreateShader(type);
    const char* src = source.c_str();
    glShaderSource(id, 1, &src, nullptr);
    glCompileShader(id);

    // Error handling
    int result;
    glGetShaderiv(id, GL_COMPILE_STATUS, &result);
    if (result == GL_FALSE)
    {
        int length;
        glGetShaderiv(id, GL_INFO_LOG_LENGTH, &length);
        char* message = (char*)alloca(length * sizeof(char));
        glGetShaderInfoLog(id, length, &length, message);
        std::cerr << "Failed to compile shader!" << 
            (type == GL_VERTEX_SHADER ? "Vertex" : "Fragment") << " shader!" << std::endl;
        std::cerr << message << std::endl;
        glDeleteShader(id);
        return 0;
    }

    return id;
}

static unsigned int CreateShader(const std::string& vertexShader, const std::string& fragmentShader)
{

    //VertexShader and FragmentShader are literal strings containing the GLSL code for the shaders. We need to compile them and link them into a shader program.
    unsigned int program = glCreateProgram();
    unsigned int vs = CompileShader(GL_VERTEX_SHADER, vertexShader);
    unsigned int fs = CompileShader(GL_FRAGMENT_SHADER, fragmentShader);

    glAttachShader(program, vs);
    glAttachShader(program, fs);
    glLinkProgram(program);
    glValidateProgram(program);

    glDeleteShader(vs);
    glDeleteShader(fs);

    return program;
}
*/

std::vector<float> generate3DGrid()
{
    std::vector<float> verts;

    for(int i=-GRID_SIZE;i<=GRID_SIZE;i++)
    {
        if (i!=0){
        // lines parallel to X (in XZ plane)
        verts.push_back(-GRID_SIZE); verts.push_back(0); verts.push_back(i);
        verts.push_back(GRID_SIZE);  verts.push_back(0); verts.push_back(i);


        // lines parallel to Z
        verts.push_back(i); verts.push_back(0); verts.push_back(-GRID_SIZE);
        verts.push_back(i); verts.push_back(0); verts.push_back(GRID_SIZE);
        }
    }

    return verts;
}

std::vector<float> generateAxisWithTicks(int size, float tickSize = 0.3f)
{
    std::vector<float> verts;

    auto addLine = [&](float x1,float y1,float z1,
                       float x2,float y2,float z2)
    {
        verts.insert(verts.end(), {x1,y1,z1});
        verts.insert(verts.end(), {x2,y2,z2});
    };

    float L = (float)size;

    // Axis lines
    addLine(-L,0,0, L,0,0); // X
    addLine(0,-L,0, 0,L,0); // Y
    addLine(0,0,-L, 0,0,L); // Z

    for(int i=-size;i<=size;i++)
    {
        if(i==0) continue;

        // X axis ticks
        addLine(i, -tickSize, 0,
                i,  tickSize, 0);

        // Y axis ticks
        addLine(-tickSize, i, 0,
                 tickSize, i, 0);

        // Z axis ticks
        addLine(0, -tickSize, i,
                0,  tickSize, i);
    }

    return verts;
}



// 2D mode axis (X and Y)
std::vector<float> generateAxisXY(int size, float tickSize = 0.15f)
{
    std::vector<float> verts;

    auto addLine = [&](float x1,float y1,float z1,
                       float x2,float y2,float z2)
    {
        verts.insert(verts.end(), {x1,y1,z1});
        verts.insert(verts.end(), {x2,y2,z2});
    };

    float L = (float)size;

    // Axis lines
    addLine(-L,0,0, L,0,0); // X
    addLine(0,-L,0, 0,L,0); // Y

    for(int i=-size;i<=size;i++)
    {
        if(i==0) continue;

        // X axis ticks
        addLine(i, -tickSize, 0,
                i,  tickSize, 0);

        // Y axis ticks
        addLine(-tickSize, i, 0,
                 tickSize, i, 0);
    }

    return verts;
}


// Generate a grid in the XY plane (for 2D mode)
std::vector<float> generate2DGrid()
{
    std::vector<float> verts;

    for(int i=-GRID_SIZE;i<=GRID_SIZE;i++)
    {
        if (i!=0){ 
            // lines parallel to X (horizontal)
            verts.push_back(-GRID_SIZE); verts.push_back(i); verts.push_back(0);
            verts.push_back(GRID_SIZE);  verts.push_back(i); verts.push_back(0);

            // lines parallel to Y (vertical)
            verts.push_back(i); verts.push_back(-GRID_SIZE); verts.push_back(0);
            verts.push_back(i); verts.push_back(GRID_SIZE);  verts.push_back(0);
        }
    }

    return verts;
}


void mouse_button_callback(GLFWwindow* window, int button, int action, int mods)
{
    if(ImGui::GetIO().WantCaptureMouse)
        return;

    if(button == GLFW_MOUSE_BUTTON_LEFT)
    {
        if(action == GLFW_PRESS)
        {
            if(is2D)
                panning = true;
            else
                rotating = true;

            glfwGetCursorPos(window, &lastX, &lastY);
        }
        else if(action == GLFW_RELEASE)
        {
            rotating = false;
            panning = false;
        }
    }
        
}


void cursor_position_callback(GLFWwindow* window, double xpos, double ypos)
{
    if(ImGui::GetIO().WantCaptureMouse)
        return;

    if(is2D && panning)
    {
        float dx = xpos - lastX;
        float dy = ypos - lastY;

        lastX = xpos;
        lastY = ypos;

        float speed = 1.0f / (zoom2D * 50.0f);

        pan2D.x -= dx * speed;
        pan2D.y += dy * speed;
    }
    else if(rotating)
    {
        float dx = xpos - lastX;
        float dy = ypos - lastY;

        lastX = xpos;
        lastY = ypos;

        float sensitivity = 0.3f;

        yaw   += dx * sensitivity;
        pitch += dy * sensitivity;

        pitch = glm::clamp(pitch,-89.0f,89.0f);
    }
}

void scroll_callback(GLFWwindow* window, double xoffset, double yoffset)
{
    if(ImGui::GetIO().WantCaptureMouse)
        return;
    if(is2D)
    {
        /* Linear zooming
        zoom2D -= yoffset * 0.1f;
        zoom2D = glm::clamp(zoom2D, 0.1f, 10.0f);
        */
        // before zoom
        double mouseX, mouseY;
        glfwGetCursorPos(window, &mouseX, &mouseY);

        // convert to world BEFORE zoom
        float shaderZoom = zoom2D * 50.0f;

        glm::vec2 worldBefore;
        worldBefore.x = (mouseX - 800.0f * 0.5f) / shaderZoom + pan2D.x;
        worldBefore.y = (600.0f * 0.5f - mouseY) / shaderZoom + pan2D.y;

        // apply zoom
        zoom2D *= (1.0f - yoffset * 0.1f);
        zoom2D = glm::clamp(zoom2D, 0.1f, 10.0f);

        // AFTER zoom
        shaderZoom = zoom2D * 50.0f;

        glm::vec2 worldAfter;
        worldAfter.x = (mouseX - 800.0f * 0.5f) / shaderZoom + pan2D.x;
        worldAfter.y = (600.0f * 0.5f - mouseY) / shaderZoom + pan2D.y;

        // adjust pan so point stays fixed
        pan2D += (worldBefore - worldAfter);
    }
    else
    {
        distance -= yoffset * 2.0f;
        distance = glm::clamp(distance,2.0f,200.0f);
    }
    
}


int main(void){
    GLFWwindow* window;

    /*INIT LIB*/ 
    if (!glfwInit())
    {
        return -1;
    }

    glfwWindowHint(GLFW_DECORATED, GLFW_TRUE);  // enable title bar, close buttons, etc.
    glfwWindowHintString(GLFW_WAYLAND_APP_ID, "my-opengl-app"); // your app id

    
    window = glfwCreateWindow(800, 600, "Hello World", NULL, NULL);

    
    glfwSetMouseButtonCallback(window, mouse_button_callback);
    glfwSetCursorPosCallback(window, cursor_position_callback);
    glfwSetScrollCallback(window, scroll_callback);

    


    if (!window)
    {
        glfwTerminate();
        return -1;
    }

    glfwMakeContextCurrent(window);
    glfwSwapInterval(1); // Enable vsync


    glewExperimental = GL_TRUE;
    GLenum err = glewInit();
    glGetError(); // clear it

    if (!glGetString(GL_VERSION)) {
        std::cout << "OpenGL not working!" << std::endl;
    }
    std::cout << "OpenGL version: " << glGetString(GL_VERSION) << std::endl;

    glEnable(GL_DEPTH_TEST);

    // After glfwMakeContextCurrent(window);
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO& io = ImGui::GetIO(); (void)io;
    ImGui::StyleColorsDark();
    ImGui_ImplGlfw_InitForOpenGL(window, true);
    ImGui_ImplOpenGL3_Init("#version 330");

    float positions[] = { //ONLY VERTICES, NO COLORS OR NORMALS stride of 2 floats (x,y) (8bytes)
        0.0f, 0.0f, 0.0f,
        0.5f, 0.5f, 0.0f,
        0.0f, 0.5f, 0.0f,
        0.5f,0.0f, 0.0f
    };

    auto grid3D = generate3DGrid();
    auto axis3D = generateAxisWithTicks(GRID_SIZE);
    std::vector<float> vertices3D = grid3D;

    vertices3D.insert(vertices3D.end(), axis3D.begin(), axis3D.end());

    auto grid2D = generate2DGrid();
    auto axis2D = generateAxisXY(GRID_SIZE);
    std::vector<float> vertices2D = grid2D;
    vertices2D.insert(vertices2D.end(), axis2D.begin(), axis2D.end());
    size_t gridVertexCount = is2D ? grid2D.size()/3 : grid3D.size()/3;

    // Current vertex buffer (will be swapped when toggling modes)
    std::vector<float>* currentVertices = is2D ? &vertices2D : &vertices3D;
    size_t vertexCount = currentVertices->size() / 3;
    bool prevIs2D = is2D;



    unsigned int indices[] = { //INDEX BUFFER (EBO) for indexed drawing
        0,1,2,
        0,3,1
    };


    unsigned int vao, vbo;
    glGenVertexArrays(1, &vao);
    glGenBuffers(1, &vbo);

    glBindVertexArray(vao);
    glBindBuffer(GL_ARRAY_BUFFER, vbo); //Bind (select) buffer to GL_ARRAY_BUFFER target
    glBufferData(GL_ARRAY_BUFFER, currentVertices->size() *sizeof(float), currentVertices->data(), GL_STATIC_DRAW); //Allocate memory for a triangles

    glVertexAttribPointer(0,3,GL_FLOAT, GL_FALSE,sizeof(float)*3,(void*)0); //Tell OpenGL how to interpret the buffer data (location 0, 2 floats per vertex, not normalized, stride of 2 floats, offset 0)
    glEnableVertexAttribArray(0); //Enable the vertex attribute array at location 0


    float quadVertices[] = {
    -1.0f, -1.0f,
     1.0f, -1.0f,
     1.0f,  1.0f,
    -1.0f, -1.0f,
     1.0f,  1.0f,
    -1.0f,  1.0f
    };

    unsigned int quadVAO, quadVBO;
    glGenVertexArrays(1, &quadVAO);
    glGenBuffers(1, &quadVBO);

    glBindVertexArray(quadVAO);
    glBindBuffer(GL_ARRAY_BUFFER, quadVBO);
    glBufferData(GL_ARRAY_BUFFER, sizeof(quadVertices), quadVertices, GL_STATIC_DRAW);

    glVertexAttribPointer(0, 2, GL_FLOAT, GL_FALSE, 2 * sizeof(float), (void*)0);
    glEnableVertexAttribArray(0);
    /*
    unsigned int buffer;
    glGenBuffers(1, &buffer); //Create buffer at 1 location

    //MAKE OPENGL INTERPRET BUFFER AND ITS ATTRIBUTES(VERTICES, NORMALS, COLOR, ETC)
    

    //Draw from vertex indices, (Not wasting memory by duplicating vertices for shared vertices in multiple triangles)
    unsigned int ebo;
    glGenBuffers(1, &ebo);
    glBindBuffer(GL_ELEMENT_ARRAY_BUFFER, ebo);
    glBufferData(GL_ELEMENT_ARRAY_BUFFER, 6 * sizeof(unsigned int), indices, GL_STATIC_DRAW);
*/
    ShaderProgramSource source = ParseShader("./res/shaders/Basic.shader");
    
    ShaderProgramSource source2 = ParseShader("./res/shaders/Grid.shader");
    ShaderProgramSource source3 = ParseShader("./res/shaders/Test.shader");


    
    /*
    std::cout << "VERTEX" << std::endl;
    std::cout << source.VertexSource << std::endl;
    std::cout << "FRAGMENT" << std::endl;
    std::cout << source.FragmentSource << std::endl;*/

    unsigned int shader = CreateShader(source.VertexSource, source.FragmentSource);
    unsigned int gridshader = CreateShader(source2.VertexSource, source2.FragmentSource);
    unsigned int testshader = CreateShader(source3.VertexSource, source3.FragmentSource);


    glUseProgram(shader);


    // Set uniform color from HERE
    GLCall(int colorLocation = glGetUniformLocation(shader, "u_Color"));
    ASSERT(colorLocation != -1);

    //GLCall(int axis2DLocation = glGetUniformLocation(gridshader, "u_Color"));
    //ASSERT(axis2DLocation != -1);

    int width, height;
    glfwGetFramebufferSize(window, &width, &height);
    float aspect = (float)width / height;


    while(!glfwWindowShouldClose(window))
    {
        glfwPollEvents();

        // Start the frame
        ImGui_ImplOpenGL3_NewFrame();
        ImGui_ImplGlfw_NewFrame();
        ImGui::NewFrame();

        // Example window
        ImGui::Begin("Test Window");
        ImGui::Checkbox("2D Mode", &is2D);
        ImGui::Checkbox("PlayBox", &playBox);


        ImGui::SliderFloat("Yaw", &yaw, -180.0f, 180.0f);
        ImGui::SliderFloat("Pitch", &pitch, -89.0f, 89.0f);
        ImGui::SliderFloat("Distance", &distance, 2.0f, 200.0f);

        ImGui::Text("Left mouse: rotate camera");
        ImGui::Text("Scroll: zoom");
        ImGui::ColorPicker4("Rec1", color1, ImGuiColorEditFlags_PickerHueWheel);
        ImGui::ColorPicker4("Rec2", color2, ImGuiColorEditFlags_PickerHueWheel);

        ImGui::End();

        if(is2D){
            playBox = false;
        }

        if(playBox){
            is2D = false;
        }
        if(is2D != prevIs2D)
        {
            currentVertices = is2D ? &vertices2D : &vertices3D;
            vertexCount = currentVertices->size() / 3;


            
            gridVertexCount = is2D ? grid2D.size()/3 : grid3D.size()/3;


            glBindBuffer(GL_ARRAY_BUFFER, vbo);
            glBufferData(GL_ARRAY_BUFFER, currentVertices->size() * sizeof(float), currentVertices->data(), GL_STATIC_DRAW);

            prevIs2D = is2D;
        }
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        
        glm::mat4 proj;
        glm::mat4 view;
        glm::mat4 model = glm::mat4(1.0);

        if(is2D)
        {
            glUseProgram(gridshader);
            //GLCall(glUniform4f(axis2DLocation, color2[0], color2[1],color2[2],color2[3])); // AXES

            glUniform2f(glGetUniformLocation(gridshader, "u_resolution"), width, height);
            glUniform2f(glGetUniformLocation(gridshader, "u_pan"), pan2D.x, pan2D.y);
            glUniform1f(glGetUniformLocation(gridshader, "u_zoom"), zoom2D * 50.0f);

            glBindVertexArray(quadVAO);
            glDrawArrays(GL_TRIANGLES, 0, 6);
            /*
            // 2D mode: orthographic view with +X to the right and +Y up.
            //proj = glm::ortho(-float(GRID_SIZE), float(GRID_SIZE), -float(GRID_SIZE), float(GRID_SIZE), -10.0f, 10.0f);
            float halfSize = GRID_SIZE * zoom2D;

            proj = glm::ortho(
            -halfSize * aspect + pan2D.x,
            halfSize * aspect + pan2D.x,
            -halfSize + pan2D.y,
            halfSize + pan2D.y,
            -10.0f, 10.0f
            );
            view = glm::lookAt(
                glm::vec3(0, 0, 1.0f),
                glm::vec3(0, 0, 0),
                glm::vec3(0, 1, 0)
            );
            // No model rotation needed; grid is already in the XY plane.
            model = glm::mat4(1.0f);*/
        }
        else if (playBox){
            glUseProgram(testshader);
            //GLCall(glUniform4f(axis2DLocation, color2[0], color2[1],color2[2],color2[3])); // AXES


            glBindVertexArray(quadVAO);
            glDrawArrays(GL_TRIANGLES, 0, 6);
        }
        else
        {
            proj = glm::perspective(glm::radians(45.0f),1000.0f/800.0f,0.1f,100.0f);
            glm::vec3 cameraPos;

            cameraPos.x = distance * cos(glm::radians(pitch)) * cos(glm::radians(yaw));
            cameraPos.y = distance * sin(glm::radians(pitch));
            cameraPos.z = distance * cos(glm::radians(pitch)) * sin(glm::radians(yaw));

            view = glm::lookAt(
                cameraPos,
                glm::vec3(0,0,0),
                glm::vec3(0,1,0)
            );
        }

        glm::mat4 MVP = proj * view * model;

        glUseProgram(shader);

        glUniformMatrix4fv(
            glGetUniformLocation(shader,"MVP"),
            1,GL_FALSE,
            glm::value_ptr(MVP)
        );

        glBindVertexArray(vao);
        GLCall(glUniform4f(colorLocation, color1[0], color1[1],color1[2],color1[3])); // GRID
        GLCall(glDrawArrays(GL_LINES, 0, (GLsizei)gridVertexCount));


        GLCall(glUniform4f(colorLocation, color2[0], color2[1],color2[2],color2[3])); // AXES
        GLCall(glDrawArrays(GL_LINES, (GLint)gridVertexCount, (GLsizei)vertexCount-gridVertexCount));

        //DRAW HERE

        // First square
        //GLCall(glDrawArrays(GL_LINES, 0, (GLsizei)vertexCount));

        // Second square
        /*
        GLCall(glUniform2f(offsetLocation, 0.5f, 0.0f));
        GLCall(glUniform4f(colorLocation, color2[0], color2[1],color2[2],color2[3])); // blue
        GLCall(glDrawElements(GL_TRIANGLES, 6, GL_UNSIGNED_INT, nullptr));
        GLCall(glDrawElements(GL_TRIANGLES, 6, GL_UNSIGNED_INT, nullptr)); //Draw 6 vertices as triangles starting from index 0 in the currently bound buffer
        */
        // Render ImGui
        ImGui::Render();
        ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
        glfwSwapBuffers(window);
    }
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplGlfw_Shutdown();
    ImGui::DestroyContext();
    glDeleteProgram(shader);
    glfwTerminate();
    return 0;
}
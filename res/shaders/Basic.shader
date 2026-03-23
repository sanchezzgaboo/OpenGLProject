#shader vertex
#version 330 core

layout (location = 0) in vec3 position;

uniform mat4 MVP;


void main()
{
    gl_Position = MVP * vec4(position, 1.0);
};

#shader fragment
#version 330 core

layout (location = 0) out vec4 color;

uniform vec4 u_Color; //Uniform variable to set the color from the application

void main()
{
   color = u_Color;
};
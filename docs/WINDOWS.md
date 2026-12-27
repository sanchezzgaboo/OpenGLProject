# OpenGL Grapher on Windows

It works on Windows 10 and Windows 11, 64 bits.

## Install

1. Open the [latest release](https://github.com/sanchezzgaboo/OpenGLProject/releases/latest).
2. Under **Assets**, click `OpenGLGrapher-Setup-1.0.0.exe`. The browser saves it in your Downloads folder.
3. Open the file.
4. If a blue window says **Windows protected your PC**, click **More info** and then **Run anyway**. Windows shows it for programs without a paid signature. Continue only if you downloaded the file from the page of step 1.
5. Choose the language, English or Spanish.
6. Mark **Create a desktop shortcut** if you want one, and click **Next** and **Install**.
7. Click **Finish**. The program opens.

It installs only for your user, so it does not ask for an administrator password. To open it again, search for "OpenGL Grapher" in the Start menu.

## First graph

1. Open the menu **File** and click **New**.
2. Click the first line and write `y = a sin(x)`.
3. The program does not know `a`, so it offers a slider. Click the button **a**.
4. Move the slider, or press the round button to move it automatically. Click the number at one of its ends to change its limits.
5. Hold the icon of a line to change its color and style, or drag it to move the line.
6. Click **3D** at the top. Open the menu **Examples**, **Surfaces**, and choose **Ripples**. Drag the graph to turn it.

Formulas are drawn while you type: `/` makes a fraction, and `sqrt`, `sum`, `int` and `pi` change into their symbols. Press the right arrow to leave a fraction, an exponent or a limit. **Functions** has a button for each one.

For a Fourier series, open **Examples**, **Fourier**, and choose **Series of a square wave**. Move the slider `N` to add terms. The gear at the right opens the settings, with the themes and colors.

**Ctrl + Z** undoes any change, also **Clear all** or an example, and **Ctrl + Y** does it again. The two arrows above the list do the same.

**File**, **Save** keeps the graph in a file that ends in `.graph`, and a double click on that file opens it.

The button **Simulate** at the top has equations in time, the magnetic field of wires, antennas, and pieces of materials. To start, open **Examples**, **Heat**, **Cube with a hot core**, or **Magnetism**, **Current loop**.

The window **About this graph** says what each example shows and how to check it. Leave the mouse over any name or button to see what it does, and press **F1** to search in the help. [The guide](GUIDE.md) goes through the window and the first simulation of each kind.

## If something fails

| Problem | Solution |
|---|---|
| "This computer could not open an OpenGL 3.3 window" | Update the graphics driver from the page of its maker: Intel, AMD or NVIDIA. It can also happen inside a remote desktop or a virtual machine. |
| It is slow | Make the window smaller, or hide some lines by clicking their icon. Equations in 3D are the heaviest. |
| A line shows a wheel that turns | It is a long calculation, such as a sum with many terms. The rest of the program works meanwhile. To stop it, delete the line or use fewer terms. |
| A line has a red message | The message says what is missing. **Help** shows examples of what you can write. |
| You want the original settings | Open the settings and click **Restore all**. |
| You want to start from zero | Close the program and delete the folder `%APPDATA%\OpenGL Grapher`. |

## Uninstall

Open **Settings**, **Apps**, search for "OpenGL Grapher" and click **Uninstall**. Your files are not deleted. The last graph and the settings stay in `%APPDATA%\OpenGL Grapher`; delete that folder too if you do not want it. The films of the smoke stay in `%LOCALAPPDATA%\OpenGL Grapher\Films`, and they can be large.

## Without installing

`OpenGLGrapher.exe` works alone. If the release includes it, download it, put it in any folder and open it.

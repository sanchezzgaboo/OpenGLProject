#ifndef FONTS_H
#define FONTS_H

// The letters of LaTeX, inside of the program: Latin Modern, by B. Jackowski, J. M. Nowacki and the GUST e-foundry, after the
// Computer Modern of D. E. Knuth. See res/fonts/GUST-FONT-LICENSE.txt
namespace fonts {
extern const unsigned char *const roman, *const math;
extern const unsigned long romanSize, mathSize;
}

#endif // FONTS_H

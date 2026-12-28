#ifndef UNITS_H
#define UNITS_H

#include "language/expression.h"

#include <array>

// Numbers with units: 5 mm + 2 cm, and an error when metres are added to volts.
//
// The program calculates with numbers in the units of the SI. In a formula a unit is a letter whose name starts with ", such as "mm,
// and it is changed for its size in the SI, 0.001, before anything is calculated. Its dimension, the powers of metre, kilogram,
// second, ampere, kelvin, mole and candela, is followed through the formula apart from the value.

struct UnitPowers {
    std::array<double, 7> of{};
    bool any = false;                      // of 0, which can be added to everything
    bool none() const;                     // a number without units
    bool same(const UnitPowers& o) const;
    UnitPowers times(const UnitPowers& o, double power = 1) const;     // this o^power
    std::string name() const;              // "a voltage", or "a quantity in kg m/s"
    std::string what() const;              // "voltage", or nothing
};

struct Unit {
    double size = 1;                       // in the SI
    UnitPowers is;
    double zero = 0;                       // of the degrees Celsius and Fahrenheit: 20 degC = 20 size + zero
    std::string latex, words;              // words: "millimetre"
};
const Unit* unitNamed(const std::string& name);                  // "mm", or null
// The units that start here, such as mm, or N and m of Nm, or none. next: where they end
std::vector<std::string> unitsAt(const std::string& text, size_t i, size_t& next);
bool isUnit(const NodePtr& n);                                   // a letter of the formula that is a unit
bool hasUnits(const NodePtr& n);

NodePtr withoutUnits(const NodePtr& n);                          // each unit is a number
// Of the value of an expression. known: the ones of its letters. throws ExpressionError when it adds metres and volts
UnitPowers dimensionOf(const NodePtr& n, const std::map<std::string, UnitPowers>& known, const Functions& functions, const Values& values);

struct UnitText { std::string latex, words; };
// The unit in which this line was written, such as mm for 5 mm + 2 cm, or null
NodePtr unitOf(const NodePtr& n);
UnitText written(double value, const NodePtr& unit);              // the value is in the SI
UnitText written(double value, const UnitPowers& is);              // in the unit that gives a number from 1 to 1000
UnitText writtenPlain(double value, const UnitPowers& is);         // in units of the SI without mili, kilo...

#endif // UNITS_H

#include <workspace.h>

void water_equivalent_pressure_opMK05(NumericUnaryOperator& water_equivalent_pressure_op, const Index& only_liquid) {
  ARTS_TIME_REPORT

  water_equivalent_pressure_op = NumericUnaryOperator{WaterEquivalentPressureMK05{.only_liquid = only_liquid != 0}};
}

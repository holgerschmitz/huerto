/*
 * field_diagnostic.hpp
 *
 *  Created on: 26 Dec 2020
 *  Author: Holger Schmitz (holger@notjustphysics.com)
 */

#ifndef HUERTO_DIAGNOSTIC_FIELD_DIAGNOSTIC_HPP_
#define HUERTO_DIAGNOSTIC_FIELD_DIAGNOSTIC_HPP_

#include "../../huerto/simulation/simulation_context.hpp"

#include <schnek/diagnostic/diagnostic.hpp>
#include <schnek/diagnostic/hdfdiagnostic.hpp>

template<typename FieldType, typename DecompositionType, typename DiagnosticType>
class FieldDiagnostic :
        public schnek::HDFGridDiagnostic<FieldType, DecompositionType, DiagnosticType>,
        public SimulationEntity
{
  protected:
    void init() override;
    DecompositionType &getDecomposition() override;
};

template<typename FieldType, typename DecompositionType, typename DiagnosticType>
void FieldDiagnostic<FieldType, DecompositionType, DiagnosticType>::init() {
  SimulationEntity::init(this);
  schnek::HDFGridDiagnostic<FieldType, DecompositionType, DiagnosticType>::init();
}

template<typename FieldType, typename DecompositionType, typename DiagnosticType>
DecompositionType &FieldDiagnostic<FieldType, DecompositionType, DiagnosticType>::getDecomposition() {
  return getContext().getDecomposition();
}

#endif /* HUERTO_DIAGNOSTIC_FIELD_DIAGNOSTIC_HPP_ */

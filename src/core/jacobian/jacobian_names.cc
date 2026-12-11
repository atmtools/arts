#include "jacobian_names.h"

#include <xml_io_stream_functional_definition.h>

#include "jac_log.h"
#include "jac_logrel.h"
#include "jac_polyfit.h"
#include "jac_rel.h"
#include "jac_rh.h"

template struct xml_io_stream_function_declaration<AtmVectorTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<AtmMatrixTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SurfaceVectorTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SurfaceMatrixTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SubsurfaceVectorTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SubsurfaceMatrixTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<LineVectorTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<LineMatrixTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SensorVectorTransformOperator::func_t>;
template struct xml_io_stream_function_declaration<SensorMatrixTransformOperator::func_t>;

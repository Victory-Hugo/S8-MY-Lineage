#pragma once
#include "mylineage/core.hpp"

// Keep the third-party types out of the public interface.
#include "io.h"
#include "utree.h"

namespace ml::delphy_bridge {
delphy::Maple_file to_maple(const Data&);
Tree from_utree(const delphy::Utree&);
} // namespace ml::delphy_bridge

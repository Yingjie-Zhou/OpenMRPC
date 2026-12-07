#pragma once

#ifdef MRPC_EXPERIMENTAL_FILESYSTEM
#include <experimental/filesystem>
namespace mrpcfs = std::experimental::filesystem;
#else
#include <filesystem>
namespace mrpcfs = std::filesystem;
#endif

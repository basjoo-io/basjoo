/**
 * @file macros.hpp
 * @author Houchen Li (houchen_li@hotmail.com)
 * @brief
 * @version 0.1
 * @date 2023-07-19
 *
 * @copyright Copyright (c) 2023 basjoo development team
 *            All rights reserved.
 *
 */

#pragma once

// An empty member marked with it takes no space. MSVC accepts [[no_unique_address]] but ignores it,
// to keep its ABI.
#ifdef _MSC_VER
#define BASJOO_NO_UNIQUE_ADDRESS [[msvc::no_unique_address]]
#else
#define BASJOO_NO_UNIQUE_ADDRESS [[no_unique_address]]
#endif

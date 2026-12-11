/*
  Copyright 2025 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef OPM_FLOWGEOMECHANICS_CGAL_HELPER
#define OPM_FLOWGEOMECHANICS_CGAL_HELPER

#include <array>
#include <vector>

double area_of_intersection(const std::vector<std::array<double,3>>& hex_org,
                            const std::vector<std::array<double,3>>& tri_org);

// Same cross-section as area_of_intersection, clipped in double precision
// (round-off differences only); no CGAL constructions.
double area_of_intersection_fast(const std::vector<std::array<double,3>>& hex,
                                 const std::vector<std::array<double,3>>& tri);

#endif // OPM_FLOWGEOMECHANICS_CGAL_HELPER

# (C) Copyright 2026- ECMWF.
#
# This software is licensed under the terms of the Apache Licence Version 2.0
# which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
# In applying this licence, ECMWF does not waive the privileges and immunities
# granted to it by virtue of its status as an intergovernmental organisation nor
# does it submit to any jurisdiction.

ecbuild_add_executable(
    TARGET    atlas-benchmark-trans-mp
    SOURCES   atlas-benchmark-trans-mp.cc
    LIBS      atlas
    NOINSTALL
    CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_executable(
    TARGET    atlas-benchmark-dirtrans-mp
    SOURCES   atlas-benchmark-dirtrans-mp.cc
    LIBS      atlas
    NOINSTALL
    CONDITION atlas_HAVE_ATLAS_TRANS
)

ecbuild_add_executable(
    TARGET    atlas-benchmark-mirlike-mp
    SOURCES   atlas-benchmark-mirlike-mp.cc
    LIBS      atlas
    NOINSTALL
    CONDITION atlas_HAVE_ATLAS_TRANS
)

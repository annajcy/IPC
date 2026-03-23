#
# Copyright 2020 Adobe. All rights reserved.
# This file is licensed to you under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License. You may obtain a copy
# of the License at http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software distributed under
# the License is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR REPRESENTATIONS
# OF ANY KIND, either express or implied. See the License for the specific language
# governing permissions and limitations under the License.
#

if(TARGET amgcl::amgcl)
    return()
endif()

message(STATUS "Third-party: creating target 'amgcl::amgcl'")

function(amgcl_import_target)
    include(boost)

    # Ready to include third-party lib
    include(CPM)
    CPMAddPackage(
        NAME amgcl
        GITHUB_REPOSITORY ddemidov/amgcl
        GIT_TAG 1.4.2
        DOWNLOAD_ONLY YES
    )

    if(NOT TARGET amgcl)
        add_library(amgcl INTERFACE)
        add_library(amgcl::amgcl ALIAS amgcl)
    endif()

    target_include_directories(amgcl SYSTEM INTERFACE
        $<BUILD_INTERFACE:${amgcl_SOURCE_DIR}>
    )
    target_link_libraries(amgcl INTERFACE Boost::boost)
endfunction()

amgcl_import_target()

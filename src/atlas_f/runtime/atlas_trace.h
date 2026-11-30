/*
 * (C) Copyright 2013 ECMWF.
 *
 * This software is licensed under the terms of the Apache Licence Version 2.0
 * which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
 * In applying this licence, ECMWF does not waive the privileges and immunities
 * granted to it by virtue of its status as an intergovernmental organisation
 * nor does it submit to any jurisdiction.
 */

#pragma once

#include <cstddef>

namespace atlas {
class Trace;
}

extern "C" {

// Initialize a null pointer, or reuse an exclusively owned trace after recording its previous interval.
atlas::Trace* atlas_Trace_init__labels_0(atlas::Trace* This, const char* file, size_t file_length, int line,
                                  const char* title, size_t title_length, int paused);
atlas::Trace* atlas_Trace_init__labels_1(atlas::Trace* This, const char* file, size_t file_length, int line,
                                           const char* title, size_t title_length, const char* label1,
                                           size_t length1, int paused);
atlas::Trace* atlas_Trace_init__labels_2(atlas::Trace* This, const char* file, size_t file_length, int line,
                                           const char* title, size_t title_length, const char* label1,
                                           size_t length1, const char* label2, size_t length2, int paused);
atlas::Trace* atlas_Trace_init__labels_3(atlas::Trace* This, const char* file, size_t file_length, int line,
                                           const char* title, size_t title_length, const char* label1,
                                           size_t length1, const char* label2, size_t length2,
                                           const char* label3, size_t length3, int paused);
atlas::Trace* atlas_Trace_init__labels_4(atlas::Trace* This, const char* file, size_t file_length, int line,
                                           const char* title, size_t title_length, const char* label1,
                                           size_t length1, const char* label2, size_t length2,
                                           const char* label3, size_t length3, const char* label4,
                                           size_t length4, int paused);
atlas::Trace* atlas_Trace_init__labels_5(atlas::Trace* This, const char* file, size_t file_length, int line,
                                           const char* title, size_t title_length, const char* label1,
                                           size_t length1, const char* label2, size_t length2,
                                           const char* label3, size_t length3, const char* label4,
                                           size_t length4, const char* label5, size_t length5, int paused);
// Ownership functions require a live pointer returned by atlas_Trace_init__*.
void retain_atlas_Trace(atlas::Trace* This);
void return_atlas_Trace(atlas::Trace* This);
void release_atlas_Trace(atlas::Trace* This);
void atlas_Trace__start(atlas::Trace* This);
void atlas_Trace__stop(atlas::Trace* This);
void atlas_Trace__pause(atlas::Trace* This);
void atlas_Trace__resume(atlas::Trace* This);
int atlas_Trace__running(atlas::Trace* This);
double atlas_Trace__elapsed(atlas::Trace* This);

}  // extern C

#ifndef OCRT_FD_STANDARD_H
#define OCRT_FD_STANDARD_H

#include "rt_absorption.h"
#include "rt_types.h"

enum { FD_VZA = 33, FD_RAA = 37 };
extern double fd_pi_l_over_f0[FD_VZA][FD_RAA][3];
extern int fd_standard_active;
int fd_standard_run(rt_case_t *scene, rt_options_t *options, rt_absorption_t *absorption,
                    const char *input_path, const char *output_path);
#endif

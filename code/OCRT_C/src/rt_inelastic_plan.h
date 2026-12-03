#ifndef OCRT_RT_INELASTIC_PLAN_H
#define OCRT_RT_INELASTIC_PLAN_H

/* Command-line wavelength planning only. No radiation field or IOP is read. */
enum rt_inelastic_process {
    RT_INELASTIC_NONE = 0,
    RT_INELASTIC_CHL = 1,
    RT_INELASTIC_CDOM = 2,
    RT_INELASTIC_RAMAN = 4,
    RT_INELASTIC_ALL = 7
};

int rt_inelastic_process(const char *name);
int rt_inelastic_preview(const char *name, int process, double output_nm, int plan_only);

#endif

#include "rt_inelastic_plan.h"
#include "rt_spectral_contract.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

/* Shared with scripts/run_hyperspectral.py. The final two fields are
   oi_shift_limits() from the standalone water Raman kernel, in cm^-1. */
static const struct {
    int cdom_first, cdom_last, chl_first, chl_last;
    double raman_low, raman_high;
} limits = {
#include "rt_inelastic_plan_limits.inc"
};

int rt_inelastic_process(const char *name)
{
    if (!strcmp(name, "none")) return RT_INELASTIC_NONE;
    if (!strcmp(name, "raman")) return RT_INELASTIC_RAMAN;
    if (!strcmp(name, "cdom")) return RT_INELASTIC_CDOM;
    if (!strcmp(name, "chl")) return RT_INELASTIC_CHL;
    if (!strcmp(name, "all")) return RT_INELASTIC_ALL;
    return -1;
}

static void add_interval(unsigned char *excitation, int first, int last)
{
    for (int nm = first; nm <= last; ++nm) excitation[nm] = 1;
}

static void print_excitation_bands(const unsigned char *excitation, int max_nm)
{
    const char *separator = "";
    for (int nm = 0; nm <= max_nm; ++nm) {
        if (!excitation[nm]) continue;
        const int first = nm;
        while (nm < max_nm && excitation[nm + 1]) ++nm;
        fprintf(stderr, "%s%d", separator, first);
        if (nm != first) fprintf(stderr, "-%d", nm);
        separator = ", ";
    }
}

/* Emit the sorted list, optionally merging the separate, possibly fractional,
   output wavelength. A shared integer excitation node appears just once. */
static void write_grid(const unsigned char *excitation, int max_nm, double output_nm,
                       int include_output, int skip_nm)
{
    int written = 0;
    putchar('[');
    for (int nm = 0; nm <= max_nm; ++nm) {
        if (!excitation[nm] || nm == skip_nm) continue;
        if (include_output && output_nm < nm) {
            printf("%s%.17g", written++ ? "," : "", output_nm);
            include_output = 0;
        }
        printf("%s%d", written++ ? "," : "", nm);
    }
    if (include_output) printf("%s%.17g", written ? "," : "", output_nm);
    putchar(']');
}

int rt_inelastic_preview(const char *name, int process, double output_nm, int plan_only)
{
    if (!isfinite(output_nm) || output_nm < RT_SPECTRAL_MIN_NM ||
        output_nm > RT_SPECTRAL_MAX_NM) {
        fprintf(stderr, "error: inelastic output wavelength must be within 330-1100 nm\n");
        return 2;
    }
    enum { max_nm = (int)RT_SPECTRAL_MAX_NM };
    unsigned char excitation[max_nm + 1] = {0};
    if (process & RT_INELASTIC_CDOM) add_interval(excitation, limits.cdom_first, limits.cdom_last);
    if (process & RT_INELASTIC_CHL) add_interval(excitation, limits.chl_first, limits.chl_last);
    if (process & RT_INELASTIC_RAMAN) {
        const int first = (int)floor(1.0 / (1.0 / output_nm + limits.raman_high / 1.e7));
        const int last = (int)ceil(1.0 / (1.0 / output_nm + limits.raman_low / 1.e7));
        add_interval(excitation, first, last);
    }
    int count = 0;
    for (int nm = 0; nm <= max_nm; ++nm) count += excitation[nm];
    const int nearest = (int)round(output_nm);
    const int shared = fabs(output_nm - nearest) <= RT_SPECTRAL_TOL_NM && excitation[nearest];
    const int additional = count - shared;
    if (process != RT_INELASTIC_NONE) {
        fprintf(stderr, "[OCRT] 비탄성 산란(%s) 선택으로 필수 여기 파장의 1 nm 탄성 시뮬레이션을 자동 활성화합니다 (계획 단계).\n"
                        "[OCRT] 필수 여기 대역 ", name);
        print_excitation_bands(excitation, max_nm);
        fprintf(stderr, " nm. 출력 1개, 여기 %d개, 추가 %d개, 중복 제거 후 총 %d개.\n",
                count, additional, additional + 1);
    }
    if (!plan_only) {
        fprintf(stderr, "error: inelastic transport is not connected. Use --plan-only to preview the required wavelengths.\n");
        return 2;
    }
    printf("{\"status\":\"planned\",\"rt_executed\":false,\"input_coverage\":\"unchecked\","
           "\"inelastic\":\"%s\",\"excitation_step_nm\":1,\"output_nm\":[%.17g],\"excitation_nm\":",
           name, output_nm);
    write_grid(excitation, max_nm, output_nm, 0, -1);
    printf(",\"additional_nm\":");
    write_grid(excitation, max_nm, output_nm, 0, shared ? nearest : -1);
    printf(",\"elastic_solve_nm\":");
    write_grid(excitation, max_nm, output_nm, !shared, -1);
    puts("}");
    return 0;
}

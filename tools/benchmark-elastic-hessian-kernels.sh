#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
BUILD_TYPE="${BUILD_TYPE:-Release}"
case "${BUILD_TYPE}" in
    Release|release)
        BUILD_DIR="${REPO_ROOT}/build/release"
        BUILD_LABEL="release"
        ;;
    Debug|debug)
        BUILD_DIR="${REPO_ROOT}/build/debug"
        BUILD_LABEL="debug"
        ;;
    *)
        BUILD_DIR="${REPO_ROOT}/build/${BUILD_TYPE}"
        BUILD_LABEL="${BUILD_TYPE}"
        ;;
esac

cmake -S "${REPO_ROOT}" -B "${BUILD_DIR}" -DCMAKE_BUILD_TYPE="${BUILD_TYPE}"
cmake --build "${BUILD_DIR}" --target IPC_bin diagnostic -j

IPC_BIN="${BUILD_DIR}/IPC_bin"
DIAG_BIN="${REPO_ROOT}/src/Projects/Diagnostic/diagnostic"

MESH_PATH="${REPO_ROOT}/input/tetMeshes/block_6x6x6.msh"
if [ ! -f "${MESH_PATH}" ]; then
    python3 "${REPO_ROOT}/tools/generate_tet_block.py" \
        --nx 6 --ny 6 --nz 6 --spacing 0.2 \
        -o "${MESH_PATH}"
fi

TIMESTAMP="$(date +%Y%m%d%H%M%S)"
OUT_ROOT="${REPO_ROOT}/output/elastic_hessian_kernels_${BUILD_LABEL}_${TIMESTAMP}"
mkdir -p "${OUT_ROOT}"

MICRO_OUT="${OUT_ROOT}/microbenchmark.txt"
(
    cd "${REPO_ROOT}"
    "${DIAG_BIN}" 0 106 "${MESH_PATH}"
) | tee "${MICRO_OUT}"

CSV_OUT="${OUT_ROOT}/scene_metrics.csv"
echo "kernel,repeat,avg_comp_grad_s,avg_h_elasticity_s,avg_matrix_computation_s,avg_descent_s,avg_newton_iters,num_steps" > "${CSV_OUT}"

summarize_run() {
    local kernel="$1"
    local repeat="$2"
    local out_dir="$3"

    shopt -s nullglob
    local info_files=("${out_dir}"/info[0-9]*.txt)
    shopt -u nullglob

    if [ "${#info_files[@]}" -eq 0 ]; then
        echo "No per-step info files found in ${out_dir}" >&2
        exit 1
    fi

    awk -v kernel="${kernel}" -v repeat="${repeat}" '
        FNR == 2 {
            iter_sum += $2;
            info_count += 1;
            next;
        }
        / s: compGrad$/ { grad_sum += $1; next; }
        / s: descent$/ { descent_sum += $1; next; }
        / s: matrixComputation$/ { matrix_sum += $1; next; }
        / s: H_elasticity$/ { hel_sum += $1; next; }
        END {
            if (info_count == 0) {
                exit 1;
            }
            printf "%s,%s,%.12g,%.12g,%.12g,%.12g,%.12g,%d\n",
                kernel, repeat,
                grad_sum / info_count,
                hel_sum / info_count,
                matrix_sum / info_count,
                descent_sum / info_count,
                iter_sum / info_count,
                info_count;
        }
    ' "${info_files[@]}" >> "${CSV_OUT}"
}

for kernel in legacy gop kron; do
    for repeat in 1 2 3; do
        RUN_OUT="${OUT_ROOT}/${kernel}_run${repeat}"
        RUN_LOG="${OUT_ROOT}/${kernel}_run${repeat}.log"
        TEMP_SCRIPT="$(mktemp "${OUT_ROOT}/block_fixed_end.XXXXXX.txt")"
        rm -rf "${RUN_OUT}"

        awk '
            /^time / {
                print "time 1 0.01";
                next;
            }
            { print }
        ' "${REPO_ROOT}/examples/block_fixed_end/block_fixed_end.txt" > "${TEMP_SCRIPT}"

        (
            cd "${REPO_ROOT}"
            "${IPC_BIN}" 100 "${TEMP_SCRIPT}" \
                -o "${RUN_OUT}" \
                --noPBar \
                --log 2 \
                --elasticKernel "${kernel}" \
                > "${RUN_LOG}" 2>&1
        ) || {
            rm -f "${TEMP_SCRIPT}"
            exit 1
        }

        summarize_run "${kernel}" "${repeat}" "${RUN_OUT}"
        rm -f "${TEMP_SCRIPT}"
    done
done

SUMMARY_MD="${OUT_ROOT}/scene_summary.md"
{
    echo "| kernel | avg compGrad (s) | avg H_elasticity (s) | avg matrixComputation (s) | avg descent (s) | avg Newton iters | repeats | compGrad speedup vs legacy | H_elasticity speedup vs legacy |"
    echo "|---|---:|---:|---:|---:|---:|---:|---:|---:|"
    awk -F, '
        NR == 1 { next }
        {
            g[$1] += $3;
            h[$1] += $4;
            m[$1] += $5;
            d[$1] += $6;
            it[$1] += $7;
            n[$1] += 1;
        }
        END {
            legacy = (n["legacy"] > 0) ? h["legacy"] / n["legacy"] : 0.0;
            legacy_grad = (n["legacy"] > 0) ? g["legacy"] / n["legacy"] : 0.0;
            order[1] = "legacy";
            order[2] = "gop";
            order[3] = "kron";
            for (i = 1; i <= 3; ++i) {
                k = order[i];
                if (n[k] == 0) {
                    continue;
                }
                gk = g[k] / n[k];
                hk = h[k] / n[k];
                mk = m[k] / n[k];
                dk = d[k] / n[k];
                itk = it[k] / n[k];
                speedup_grad = (legacy_grad > 0.0 && gk > 0.0) ? legacy_grad / gk : 1.0;
                speedup = (legacy > 0.0 && hk > 0.0) ? legacy / hk : 1.0;
                printf "| %s | %.6g | %.6g | %.6g | %.6g | %.6g | %d | %.6g | %.6g |\n",
                    k, gk, hk, mk, dk, itk, n[k], speedup_grad, speedup;
            }
        }
    ' "${CSV_OUT}"
} > "${SUMMARY_MD}"

echo "Microbenchmark: ${MICRO_OUT}"
echo "Scene CSV: ${CSV_OUT}"
echo "Scene summary: ${SUMMARY_MD}"

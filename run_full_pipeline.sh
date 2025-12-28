#!/bin/bash

# ==============================================================================
# 脚本名称: run_full_pipeline.sh
# 描述: 优化的 RNA-Seq 自动化分析流程 (茶树转录组)
# 作者: Antigravity (Google Deepmind)
# 功能: 
#   1. 质量控制 (fastp)
#   2. 参考基因组准备 (自动清洗 Fasta 头与构建 Hisat2 索引)
#   3. 比对与排序 (Hisat2 | Samtools Sort, 无中间 SAM 文件)
#   4. 转录本定量 (Stringtie)
# 优化:
#   - 管道化操作减少 I/O
#   - 错误处理与断点续跑
#   - 高并发利用 (24核优化)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. 设置与环境 (Strict Mode)
# ------------------------------------------------------------------------------
set -euo pipefail

# ------------------------------------------------------------------------------
# 2. 全局变量定义
# ------------------------------------------------------------------------------
# 目录路径 (请根据实际情况调整)
BASE_DIR="/home/luxiaofengplus/teaplant_catechin_scan"
WORKDIR="${BASE_DIR}/analysis"
RAW_DATA_DIR="${BASE_DIR}/data/RNA_Seq"
GENOME_ROOT="${BASE_DIR}/data/NGDC_Genomes"
CSV_FILE="${WORKDIR}/run.csv"

# CPU 线程配置 (总共 24 核)
# Hisat2 使用 16 核，Samtools sort 使用 4 核，预留 4 核给系统与其他 I/O
THREADS_ALIGN=16
THREADS_SORT=4
THREADS_FASTP=8

# 创建输出目录结构
mkdir -p "${WORKDIR}/logs"
mkdir -p "${WORKDIR}/01_clean_data"
mkdir -p "${WORKDIR}/02_mapping"
mkdir -p "${WORKDIR}/03_quant"

# 日志函数
log_info() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [INFO] $1"
}

log_error() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] [ERROR] $1" >&2
}

# ------------------------------------------------------------------------------
# 3. 辅助函数: 准备参考基因组
# ------------------------------------------------------------------------------
prepare_genome() {
    local genome_id=$1
    local genome_dir="${GENOME_ROOT}/${genome_id}"
    local raw_fasta="${genome_dir}/${genome_id}.fna"    # 假设原始后缀为 .fna，可视情况调整
    local clean_fasta="${genome_dir}/${genome_id}.clean.fa"
    local index_prefix="${genome_dir}/${genome_id}_index"

    # 3.1 检查基因组目录
    if [ ! -d "${genome_dir}" ]; then
        log_error "基因组目录不存在: ${genome_dir}"
        return 1
    fi

    # 3.2 查找 FASTA 文件 (如果 .fna 不存在，尝试找 .fa 或 .fasta)
    if [ ! -f "${raw_fasta}" ]; then
        raw_fasta=$(find "${genome_dir}" -name "*.fa" -o -name "*.fasta" -o -name "*.fna" | head -n 1)
        if [ -z "${raw_fasta}" ]; then
            log_error "在 ${genome_dir} 未找到 FASTA 文件"
            return 1
        fi
    fi

    # 3.3 清清洗 FASTA 头 (自我修正)
    # 如果 clean_fasta 不存在，或者原始文件更新了，则重新生成
    if [ ! -f "${clean_fasta}" ]; then
        log_info "正在清洗 FASTA 头信息: ${genome_id} ..."
        # 使用 awk 只保留 >ID 部分，去除多余描述，防止 StringTie 报错
        awk '{if($0~/^>/) print $1; else print $0}' "${raw_fasta}" > "${clean_fasta}"
        log_info "FASTA 清洗完成: ${clean_fasta}"
    else
        log_info "已检测到清洗后的 FASTA: ${clean_fasta}"
    fi

    # 3.4 检查并构建 Hisat2 索引
    if [ -f "${index_prefix}.1.ht2" ]; then
        log_info "Hisat2 索引已存在，跳过构建: ${index_prefix}"
    else
        log_info "开始构建 Hisat2 索引 (可能需要一段时间)..."
        hisat2-build -p "${THREADS_ALIGN}" "${clean_fasta}" "${index_prefix}" > "${WORKDIR}/logs/${genome_id}_index.log" 2>&1
        log_info "索引构建完成。"
    fi

    # 返回清洗后的 FASTA 路径和索引前缀供后续使用
    echo "${clean_fasta}|${index_prefix}"
}

# ------------------------------------------------------------------------------
# 4. 主流程循环
# ------------------------------------------------------------------------------
# 检查 CSV 文件
if [ ! -f "${CSV_FILE}" ]; then
    log_error "Run CSV 文件未找到: ${CSV_FILE}"
    exit 1
fi

# 读取 CSV (忽略第一行表头)
# 使用 sed 处理可能的 Windows 换行符 (\r)
sed '1d' "${CSV_FILE}" | tr -d '\r' | while IFS=, read -r ref_genome_id sample_id run_title remainder; do
    
    # 跳过空行
    if [ -z "${ref_genome_id}" ] || [ -z "${sample_id}" ]; then
        continue
    fi

    log_info "=================================================================="
    log_info "正在处理样本: ${sample_id} (参考基因组: ${ref_genome_id})"
    log_info "=================================================================="

    # --- 路径定义 ---
    # 输入 FastQ (假设是双端测序 _1.fastq.gz, _2.fastq.gz 或 _1.fq.gz)
    # 这里需要根据实际文件命名惯例进行匹配，假设是 Sample_ID_1.fq.gz
    r1_in="${RAW_DATA_DIR}/${sample_id}_1.fq.gz"
    r2_in="${RAW_DATA_DIR}/${sample_id}_2.fq.gz"
    
    # 如果找不到 .fq.gz，尝试 .fastq.gz
    if [ ! -f "${r1_in}" ]; then
        r1_in="${RAW_DATA_DIR}/${sample_id}_1.fastq.gz"
        r2_in="${RAW_DATA_DIR}/${sample_id}_2.fastq.gz"
    fi

    if [ ! -f "${r1_in}" ]; then
        log_error "找不到输入文件: ${r1_in}，跳过该样本。"
        continue
    fi

    # 输出路径
    # Clean Data
    r1_clean="${WORKDIR}/01_clean_data/${sample_id}_1.clean.fq.gz"
    r2_clean="${WORKDIR}/01_clean_data/${sample_id}_2.clean.fq.gz"
    fastp_json="${WORKDIR}/01_clean_data/${sample_id}_fastp.json"
    fastp_html="${WORKDIR}/01_clean_data/${sample_id}_fastp.html"
    
    # Mapping
    bam_file="${WORKDIR}/02_mapping/${sample_id}.sorted.bam"
    
    # Quant
    stringtie_out_dir="${WORKDIR}/03_quant/${sample_id}"
    stringtie_gtf="${stringtie_out_dir}/${sample_id}.gtf"
    gene_abund="${stringtie_out_dir}/${sample_id}.gene_abund.tab"
    final_output="${stringtie_out_dir}/t_data.ctab" # stringtie -B 生成的文件之一

    # --- 恢复逻辑 (Resume Logic) ---
    # 检查最终目标文件是否存在且非空 (StringTie 生成的 .gtf 或丰度文件)
    if [ -s "${gene_abund}" ]; then
        log_info "样本 ${sample_id} 的结果已存在 (${gene_abund})，跳过。"
        continue
    fi

    # ----------------------------------------------------------
    # 步骤 1: Fastp 质控
    # ----------------------------------------------------------
    if [ -f "${r1_clean}" ] && [ -f "${r2_clean}" ]; then
        log_info "Clean reads 已存在，跳过 Fastp。"
    else
        log_info "Step 1: 运行 Fastp QC..."
        fastp \
            -i "${r1_in}" -I "${r2_in}" \
            -o "${r1_clean}" -O "${r2_clean}" \
            -j "${fastp_json}" -h "${fastp_html}" \
            --thread "${THREADS_FASTP}" \
            --detect_adapter_for_pe \
            2> "${WORKDIR}/logs/${sample_id}_fastp.log"
    fi

    # ----------------------------------------------------------
    # 步骤 2: 准备基因组 (在子 shell 中调用以捕获输出)
    # ----------------------------------------------------------
    log_info "Step 2: 检查/准备参考基因组..."
    
    # 捕获函数输出
    genome_info=$(prepare_genome "${ref_genome_id}") || {
        log_error "基因组准备失败: ${ref_genome_id}"
        continue
    }
    
    # 解析返回值 "clean_fasta|index_prefix"
    clean_fasta=$(echo "${genome_info}" | cut -d'|' -f1)
    index_prefix=$(echo "${genome_info}" | cut -d'|' -f2)

    # 相应的 GFF/GTF 文件 (用于 StringTie 指导组装)
    # 假设注释文件在 genome_dir 下，以 .gff 或 .gtf 结尾
    genome_dir="${GENOME_ROOT}/${ref_genome_id}"
    annotation_file=$(find "${genome_dir}" -name "*.gff*" -o -name "*.gtf" | head -n 1)

    if [ -z "${annotation_file}" ]; then
        log_error "未找到注释文件 (GFF/GTF) 于: ${genome_dir}，StringTie 需要此文件。"
        # 根据需求，如果必须有 GFF 才能跑 StringTie 引导模式 (-G)，则可能需要跳过
        continue
    fi

    # ----------------------------------------------------------
    # 步骤 3 & 4: Hisat2 比对 | Samtools 排序
    # ----------------------------------------------------------
    if [ -s "${bam_file}" ]; then
        log_info "BAM 文件已存在，跳过比对。"
    else
        log_info "Step 3 & 4: 运行 Hisat2 比对并流式传输到 Samtools Sort..."
        
        # 核心优化: 管道操作，无中间 sam 文件
        # --dta: 为 StringTie 优化
        # samtools sort -@: 排序线程数
        hisat2 -p "${THREADS_ALIGN}" --dta \
            -x "${index_prefix}" \
            -1 "${r1_clean}" -2 "${r2_clean}" \
            2> "${WORKDIR}/logs/${sample_id}_hisat2.log" \
            | samtools sort -@ "${THREADS_SORT}" -o "${bam_file}" -
            
        # 建立 BAM 索引 (可选，但推荐)
        samtools index -@ "${THREADS_SORT}" "${bam_file}"
    fi

    # ----------------------------------------------------------
    # 步骤 5: StringTie 定量
    # ----------------------------------------------------------
    log_info "Step 5: 运行 StringTie 定量..."
    
    mkdir -p "${stringtie_out_dir}"
    
    # -e: 仅限制在参考注释中 (若需要发现新转录本去掉 -e)
    # -B: 生成 Ballgown 输入表
    # -A: 输出基因丰度文件
    # -G: 参考注释文件
    stringtie "${bam_file}" \
        -p "${THREADS_ALIGN}" \
        -G "${annotation_file}" \
        -e \
        -B \
        -o "${stringtie_gtf}" \
        -A "${gene_abund}" \
        2> "${WORKDIR}/logs/${sample_id}_stringtie.log"

    log_info "样本 ${sample_id} 处理完成！"

done

log_info "所有任务处理完毕。"

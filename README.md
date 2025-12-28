# Camellia sinensis RNA-Seq Analysis Pipeline

这是一个专为茶树 (*Camellia sinensis*) 转录组数据分析设计的自动化 Bash 脚本流程。它集成了从原始数据质控到基因表达量定量的全套分析步骤，并针对多核服务器进行了性能优化。

## 功能特性 (Features)

*   **自动化流程**: 一键完成 QC、参考基因组构建、比对、排序、定量。
*   **高性能优化**:
    *   **管道化 (Piping)**: Hisat2 比对结果直接通过管道传输给 Samtools 进行排序，无需生成中间的 SAM 文件，大幅减少磁盘 I/O。
    *   **并行计算**: 默认配置针对 24 核环境优化 (Hisat2 16核 + Samtools 4核)。
*   **健壮性设计**:
    *   **断点续跑**: 自动检测已完成的样本，跳过已有的结果文件。
    *   **错误处理**: 严格的 Bash 模式 (`set -euo pipefail`)，遇到错误立即停止。
    *   **自动修正**: 自动清洗参考基因组 FASTA 文件的 Header，防止下游软件报错。
*   **详细日志**: 每个样本的每一步操作都有独立的日志记录。

## 依赖软件 (Prerequisites)

请确保系统环境变量中包含以下软件，或在脚本中指定绝对路径：

*   [fastp](https://github.com/OpenGene/fastp) (质控)
*   [HISAT2](http://daehwankimlab.github.io/hisat2/) (比对)
*   [samtools](http://www.htslib.org/) (格式转换与排序)
*   [StringTie](https://ccb.jhu.edu/software/stringtie/) (转录本组装与定量)

## 目录结构 (Directory Structure)

脚本采用以下默认目录结构（可在脚本中修改）：

```text
project_root/
├── data/
│   ├── RNA_Seq/             # 原始测序数据 (*_1.fq.gz, *_2.fq.gz)
│   └── NGDC_Genomes/        # 参考基因组目录
│       └── {genome_id}/     # 每个基因组一个子目录
│           ├── {genome_id}.fna      # 基因组 FASTA
│           └── {genome_id}.gff/gtf  # 基因组注释
└── analysis/
    ├── run.csv              # 运行配置文件
    ├── run_full_pipeline.sh # 本脚本
    ├── 01_clean_data/       # fastp 输出 (Clean reads, HTML report)
    ├── 02_mapping/          # hisat2/samtools 输出 (Sorted BAM)
    ├── 03_quant/            # stringtie 输出 (GTF, Abundance tab)
    └── logs/                # 运行日志
```

## 使用方法 (Usage)

### 1. 准备输入文件
确保 `run.csv` 文件存在于 `analysis` 目录下。格式为 CSV，第一行为表头，后续每行为一个样本：

```csv
Ref_Genome_ID,Sample_ID,Description
CSA,Sample_A,Control_Replicate_1
CSA,Sample_B,Treatment_Replicate_1
...
```

*   `Ref_Genome_ID`: 对应 `data/NGDC_Genomes/` 下的目录名。
*   `Sample_ID`: 对应 `data/RNA_Seq/` 下的文件名前缀 (例如 `Sample_A_1.fq.gz`)。

### 2. 配置脚本
打开 `run_full_pipeline.sh`，根据您的服务器环境调整顶部变量：

```bash
BASE_DIR="/path/to/your/project"
THREADS_ALIGN=16  # Hisat2 线程数
THREADS_SORT=4    # Samtools sort 线程数
```

### 3. 运行脚本
给脚本添加执行权限并运行：

```bash
chmod +x run_full_pipeline.sh
./run_full_pipeline.sh
```

或者后台运行并保存总日志：

```bash
nohup ./run_full_pipeline.sh > pipeline.log 2>&1 &
```

## 输出结果 (Outputs)

*   **`01_clean_data/`**: 包含质控后的 clean reads 和 `.html` 质控报告。
*   **`02_mapping/`**: 包含比对并排序后的 `.sorted.bam` 文件及其索引。
*   **`03_quant/`**: 每个样本一个子目录，包含 StringTie 生成的 `.gtf` 文件和基因丰度表 (`.gene_abund.tab`)。

## License

MIT License

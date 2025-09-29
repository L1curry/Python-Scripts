# Python-Scripts（其它Python脚本存放处）
BoldSeqFilter.py 工具帮助文档
BoldSeqFilter.py 是一款用于并行提取 BOLD 数据库 FASTA 文件（或压缩包）中的 COI-5P 序列，并进行去重处理的工具，支持多进程加速，同时可输出去重后的序列文件及元数据文件。
一、工具概述
核心功能：
从 FASTA 格式文件（或 .gz/.zip/.tar.gz/.tgz 压缩包）中批量提取 COI-5P 序列
对提取的序列进行去重操作
支持多进程并行处理，提升效率
可输出去重后的 FASTA 序列文件和元数据 TSV 文件
提供测试模式和内存优化模式（SQLite）
二、参数说明
1. 必选参数
参数	说明
-h, --help	显示工具帮助信息，无需额外参数。
-i INPUT [INPUT ...]	输入文件路径，支持 1 个或多个文件，文件类型包括：
- 原始 FASTA 文件
- 压缩包（.gz、.zip、.tar.gz、.tgz）
-o OUTPUT_FASTA	输出去重后的 COI-5P 序列文件，格式为 FASTA，需指定完整路径（如 ./dedup_coi.fasta）。
-t OUTPUT_TSV	输出元数据文件，格式为 TSV（制表符分隔），需指定完整路径（如 ./coi_metadata.tsv），包含序列相关的元数据信息。
2. 可选参数
参数	说明	默认值
--use-sqlite	使用 SQLite 数据库进行序列去重和聚合操作，优势：节省内存，劣势：处理速度较慢，适合大文件场景。	不启用
--sqlite-db SQLITE_DB	SQLite 数据库文件路径，仅在启用 --use-sqlite 时生效，需指定完整路径（如 ./coi_dedup.db）。	无（需手动指定）
--test	测试模式：仅处理每个工作进程（worker）中的前 N 条 COI-5P 序列，用于快速验证工具运行逻辑。	不启用
--test-n TEST_N	测试模式下，每个 worker 处理的 COI-5P 序列数量，仅在启用 --test 时生效。	1000
--workers WORKERS	并行处理的工作进程数量，建议根据 CPU 核心数调整（如 4 核 CPU 可设为 3）。	CPU 核心数 - 1
--verbose, -v	启用详细日志模式，输出处理过程中的关键信息（如文件读取进度、去重数量等），便于问题排查。	不启用
三、使用示例
示例 1：基础提取与去重（默认多进程）
从 input1.fasta 和 input2.tar.gz 中提取 COI-5P 序列，去重后输出到 dedup_coi.fasta，元数据输出到 coi_meta.tsv，使用默认进程数（CPU-1）：
bash
BoldSeqFilter.py -i input1.fasta input2.tar.gz -o dedup_coi.fasta -t coi_meta.tsv
示例 2：测试模式（快速验证）
仅处理每个 worker 的前 500 条序列，验证工具是否正常运行：
bash
BoldSeqFilter.py -i test_input.gz -o test_dedup.fasta -t test_meta.tsv --test --test-n 500 -v
示例 3：大文件内存优化（启用 SQLite）
处理超大压缩包 large_coi.zip，使用 SQLite 节省内存，指定 4 个 worker 进程：
bash
BoldSeqFilter.py -i large_coi.zip -o large_dedup.fasta -t large_meta.tsv --use-sqlite --sqlite-db coi_db.db --worke

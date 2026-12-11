# snakemake-warp-workflows

用 Snakemake 重写 WARP 的部分分析流程。

- 流程目录：`workflows/`，每个流程自带配置、示例样本表与说明文档。
- 可复用分析步骤：`wrappers/`。
- 镜像清单：`container_images.tsv`（供离线环境手动拉取 Singularity 镜像）。

当前已实现：[WGS 胚系单样本流程](workflows/wgs_germline_single_sample/README.md)。

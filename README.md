# snakemake-warp-workflows

用 Snakemake 重写 WARP 的部分分析流程。

- 流程目录：`workflows/`，每个流程自带配置、示例样本表、说明文档、镜像清单`container_images.tsv`（供离线环境手动拉取 Singularity 镜像）。
- 可复用分析步骤：`wrappers/`。

当前已实现：
- [WGS 胚系单样本流程](workflows/wgs_germline_single_sample/README.md)
- [WES 胚系单样本流程](workflows/wes_germline_single_sample/README.md)
- [线粒体单样本流程](workflows/mitochondria_single_sample/README.md)。

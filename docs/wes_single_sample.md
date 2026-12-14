## 全外显子组胚系单样本分析流程

使用snakemake重写warp的全外显子组胚系单样本分析流程。

参考资料在：https://broadinstitute.github.io/warp/docs/Pipelines/Exome_Germline_Single_Sample_Pipeline/README。

流程代码在：[https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/dna_seq/germline/single_sample/exome/ExomeGermlineSingleSample.wdl](https://github.com/broadinstitute/warp/blob/develop/pipelines/wdl/dna_seq/germline/single_sample/exome/ExomeGermlineSingleSample.wdl)。本地镜像仓库为：`/Users/yangqun/src/warp`。

流程要求如下：
- 输入文件除了uBAM格式外，额外支持fastq文件的输入（包含单端、双端）。
- 分析模式中，不要包含任何dragen相关的步骤，只考虑使用bwa / gatk等常规工具。
- 分析逻辑中，将`reblocking`步骤设置为可选步骤，默认不执行。
- 按照样本来组织各个步骤的结果。
- 准备好测试数据的信息，可以补充到说明文档或者配置文件中。

开发要求如下：
- 我的机器为MacOS开发机器，不要安装任何软件、下载任何数据库，只做最简单的测试，提供说明文档。
- warp流程中很多步骤使用了docker镜像，将这些镜像地址提取到文件中，便于后续手动下载。流程中使用singularity镜像替代。
- 此仓库会像官方仓库一样存放许多流程，设置合理的结构。将流程中的分析步骤抽离为snakemake的wrapper，便于后续与其他流程共用。流程的说明文档放在流程目录下，不要放在根目录下的README中。

运行要求如下：
- 支持单样本、多个样本的批量分析。
- 运行程序的工作目录，不是流程所在的目录。

已经实现了全基因组胚系单样本分析流程，在`../workflows/wgs_germline_single_sample`路径下，可以参考这个实现。注意，WGS和WES流程中会重用绝大部分代码，考虑代码的重用性。

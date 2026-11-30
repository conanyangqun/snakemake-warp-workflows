# AI 辅助开发与人工审核流程

适用范围：本仓库中所有流程、wrapper、配置和文档的改动。原则是：**AI 生成初稿，分支开发，Draft PR 审核，CI 通过后合并**，不直接向 `main` 推送未经审核的代码。

## 1. 开发前

- 从最新的 `main` 分支创建 feature branch。
- 一个逻辑变更一个 PR；不要把多个不相关改动混在一起。
- 本仓库会承载多个流程，建议按下面粒度拆分：
  - `wrappers/` 的改动单独一个 PR（共享代码，影响所有流程）；
  - 单个流程目录下的 Snakefile、rules、config、test、README 一个 PR；
  - 根 README、`.gitignore` 等仓库级杂项一个 PR。
- 个人仓库不需要 fork，直接推到 `origin` 后对 `main` 开 PR；外部协作才使用 fork + PR。

## 2. 提交与推送

```bash
git switch main
git pull
git switch -c feat/<short-name>

git add <本次改动的文件>
git commit -m "feat: <简短说明>"

git push -u origin feat/<short-name>
```

以本次 WGS 流程为例，可拆成多次提交：

```bash
git add wrappers/
git commit -m "feat: add reusable WGS analysis wrappers"

git add workflows/wgs_germline_single_sample/Snakefile \
        workflows/wgs_germline_single_sample/config.yaml \
        workflows/wgs_germline_single_sample/samples.tsv \
        workflows/wgs_germline_single_sample/rules/
git commit -m "feat: add WGS germline single-sample workflow"

git add container_images.tsv docs/ \
        workflows/wgs_germline_single_sample/README.md \
        workflows/wgs_germline_single_sample/test/
git commit -m "docs: add WGS workflow docs and test fixtures"

git add README.md .gitignore
git commit -m "chore: update repo overview and ignore rules"

git push -u origin feat/wgs-single-sample
```

## 3. 开 Draft PR

推送后到 GitHub 选择 **Create draft pull request**，目标分支为 `main`。PR 描述建议使用以下模板：

```markdown
## 状态
- [x] AI 生成初稿
- [ ] 人工逐项审核中
- [ ] CI 通过
- [ ] 可合并

## 本 PR 内容
<简要说明本次改动，以及对应 WARP WDL 的哪些步骤。>

## 审核清单
- [ ] 对照 WARP WDL 核对流程步骤
- [ ] 确认无 DRAGEN 步骤
- [ ] 确认 reblock 默认关闭
- [ ] uBAM / 单端 FASTQ / 双端 FASTQ 输入路径
- [ ] 工作目录与流程目录解耦
- [ ] 容器镜像清单与配置一致
- [ ] 结果按样本分目录
- [ ] 函数 docstring 与类型注释
- [ ] snakemake -n 在 CI 通过
```

## 4. 人工审核

1. 在 PR 的 **Files changed** 页面逐文件、逐行查看。
2. 发现问题就在对应代码行留 review comment，写明问题与建议。
3. 按审核清单逐项核对，确认一项勾一项；未确认的项保持未勾选。
4. 修改后继续提交并 push 到同一分支，PR 会自动更新，不需要重开。
5. 评论处理完成后标记为 resolved。
6. 全部确认后，把 PR 从 Draft 转为 **Ready for review**。

审核重点：

- AI 容易出错的地方：路径解析、命令参数拼写、配置默认值、wildcard 与 checkpoint 逻辑。
- 科学逻辑：流程步骤是否与 WDL 对齐、是否包含被禁止的步骤、可选步骤默认值是否正确。
- 可复现性：镜像版本是否固定、测试配置是否能独立跑通。

### 人工审核操作要点

- 打开 PR 的 **Files changed** 页面，按文件逐个、逐行查看；不要只看 diff 统计或 CI 结果。
- 先看共享代码：`wrappers/` 的改动会影响所有流程，优先核对命令参数、路径、类型注解和版本化目录；再看流程规则与配置，最后看文档和仓库级文件。
- 对每个改动问三个问题：改动是否必要、是否与现有约定一致、是否可能破坏其他流程。
- 对 AI 生成初稿，重点核对路径解析、命令参数拼写、配置默认值、wildcard 与 checkpoint 逻辑。
- 涉及科学逻辑时，对照对应 WARP WDL：步骤是否齐全、是否引入被禁止的步骤、可选步骤默认值是否正确。
- 涉及可复现性时，确认镜像版本固定、测试配置与占位文件能独立跑通 dry-run。
- 发现问题就在对应代码行留 review comment，写明问题与建议；修改后继续提交并 push 到同一分支，PR 自动更新，不需要重开。
- 按 PR 正文的审核清单逐项核对，确认一项勾一项；未确认的保持未勾选。`CI 通过` 一项以 GitHub Checks 结果为准。
- 评论处理完成后标记为 resolved，再把 PR 从 Draft 转为 **Ready for review**。

## 5. 合并

合并前必须满足：

- 审核清单全部勾选。
- CI 通过，尤其是 `snakemake -n` dry-run（本机未安装 Snakemake 时依赖 CI）。
- PR 中没有 unresolved conversation。

推荐用 **Squash and merge**，合并后删除 feature branch。

### PR 被拒绝后的处理

先判断拒绝原因，再决定后续动作；不要直接向 `main` 推送被拒内容，也不要通过强推或关闭 CI 来绕过检查。

- **CI 失败或少量审核意见**：留在原 feature branch 修复。修改后继续提交并 push 到同一分支，PR 会自动更新；逐条回复 review comment，处理完后标记为 resolved，再重新请求审核。
- **方案或科学逻辑被否定**：先和审核人确认结论。确认不做就关闭 PR（`Close pull request`），并在关闭说明里写清原因；分支可保留作记录，确认无用后再删除本地和远端分支。
- **需要换方案继续**：从最新的 `main` 新建 feature branch，按新方案重开 PR，并在描述中说明与旧 PR 的关系。旧 PR 保持关闭，不要在原分支上继续堆提交。
- **范围过大被要求拆分**：按 `wrappers/`、单个流程、文档与仓库级杂项拆成多个 PR，每个 PR 单独走审核清单和 CI。
- **确认废弃**：删除本地和远端 feature branch，清理未跟踪的临时文件；不要把 CI 失败产生的日志或缓存提交进仓库。
- 重新提交审核时，仍按第 6 节更新 AI 声明；未重新审核通过前，不要勾选“可合并”。

## 6. AI 声明写法

状态不同，写法也要不同：

- 还没审核：`AI 生成初稿，待人工审核`。
- 审核完成后：`AI 生成初稿，人工已逐项审核`。

不要把“已审核”提前写上去。更推荐写具体一些，例如：

> 本 PR 由 AI 辅助生成初稿。我已对照 WDL 核对流程步骤，确认无 DRAGEN、`reblock` 默认关闭，并在 CI 中执行 dry-run 验证。

如果仓库或团队没有 AI 披露要求，可以不写；有规范时按规范写。

## 7. 大仓库注意事项

- 共享 `wrappers/` 的改动会影响所有流程，需单独 PR 并说明是否 breaking change。
- 每个流程的 README、config、test 放在流程自己的目录下，不要堆到根 README。
- CI 可按路径过滤：只改某个流程就只跑该流程的 dry-run；改了 wrappers 则跑所有依赖它的流程。

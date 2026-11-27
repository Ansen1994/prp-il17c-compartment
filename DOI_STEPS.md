# 拿到代码 DOI 的 5 步（GitHub + Zenodo）

> 目标：为 PLOS 的 "Code and data availability" 提供一个可解析的仓库 DOI。
> 整个目录已备好：`submission/PLOS_ONE/04_Code/`（185 个文件，22.9 MB，含 README/LICENSE/CITATION.cff）。

1. **建 GitHub 仓库**：GitHub → New repository → 名称建议 `prp-il17c-compartment` → Public → 不要勾选初始化文件（README/License 我们已有）。
2. **上传目录**：在仓库页点 *uploading an existing file*，把 `04_Code/` **里面的内容**（不是这一层文件夹）整体拖进去 → Commit。
   或用命令行：
   ```bash
   cd submission/PLOS_ONE/04_Code
   git init && git add . && git commit -m "code v1.0.0"
   git branch -M main
   git remote add origin https://github.com/<你的账号>/prp-il17c-compartment.git
   git push -u origin main
   ```
3. **连 Zenodo**：登录 zenodo.org → Settings → GitHub → 找到该仓库 → 开关拨到 **ON**。
4. **发 Release 拿 DOI**：GitHub 仓库 → Releases → *Create a new release* → Tag `v1.0.0` → Publish。
   回到 Zenodo 的该仓库页面，会看到 **DOI**（形如 `10.5281/zenodo.XXXXXXX`）。
5. **把 DOI 告我**：我会把它写进正文 Methods 的 "Code and data availability"（当前是占位），并重出 PLOS 稿。

## 替换用的模板（我可代改）

> All analysis code and derived result tables are available at
> https://github.com/&lt;account&gt;/prp-il17c-compartment (archived at
> https://doi.org/10.5281/zenodo.XXXXXXX).

拿到 DOI 后我只需要 30 秒就能改完并重建 `Manuscript_PLOS_v2.{docx,pdf}`。

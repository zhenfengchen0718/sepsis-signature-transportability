> **状态：已完成。** 仓库已发布于 
> https://github.com/zhenfengchen0718/sepsis-signature-transportability
> 以下内容保留作为记录与后续更新参考。

---

# 如何把本仓库发布到网上（3 选 1）

本目录已经初始化成 git 仓库并完成首次提交（commit `6b65610`，35 个文件），
只差"推送到一个公开网址"这一步。

---

## 方案 A：GitHub（最通用，推荐）

### 第 1 步：注册（约 3 分钟）

1. 打开 https://github.com/signup
2. 用邮箱注册，设置密码
3. **用户名**就是将来出现在链接里的那段：
   - 只能是字母、数字、连字符
   - 不能用中文、不能用空格
   - 建议：`zhenfengchen` 或 `zhenfeng-chen` 或 `czf-lab`

### 第 2 步：新建仓库（约 1 分钟）

1. 登录后点右上角 **+** → **New repository**
2. Repository name 填：`sepsis-signature-transportability`
3. 选择 **Public**（必须是公开，否则审稿人打不开）
4. **不要**勾选 "Add a README file"（本地已有）
5. 点 **Create repository**

### 第 3 步：推送（复制粘贴 2 行命令）

在本目录下打开 PowerShell，执行：

```powershell
cd "D:\陈镇锋\生信分析\07_code_repo"
git remote add origin https://github.com/你的用户名/sepsis-signature-transportability.git
git push -u origin main
```

第一次推送会弹出 GitHub 登录窗口，按要求授权即可。
若要输入密码，需使用 **Personal Access Token**（GitHub 已不支持账号密码）：
Settings → Developer settings → Personal access tokens → Tokens (classic) → Generate new token，
勾选 `repo` 权限，把生成的 token 当密码粘贴。

### 第 4 步：验证

浏览器打开 `https://github.com/你的用户名/sepsis-signature-transportability`，
能看到 README 即成功。

---

## 方案 B：Gitee 码云（国内访问快）

流程与 GitHub 几乎相同：

1. 注册 https://gitee.com
2. 新建仓库，设为 **开源**
3. 推送：
   ```powershell
   cd "D:\陈镇锋\生信分析\07_code_repo"
   git remote add origin https://gitee.com/你的用户名/sepsis-signature-transportability.git
   git push -u origin main
   ```

论文里把链接写成 `https://gitee.com/...`。多数期刊接受，但少数欧美期刊更认 GitHub。

---

## 方案 C：Zenodo（可生成 DOI，最规范）

Zenodo 给仓库分配一个**永久 DOI**，这是目前数据/代码引用最标准的方式，
而且可以和 GitHub 自动关联：

1. 注册 https://zenodo.org（可用 GitHub 账号登录）
2. Settings → GitHub → 打开目标仓库的开关
3. 回到 GitHub，在仓库页面 **Releases** → **Create a new release**，随意打个 tag（如 `v1.0`）
4. Zenodo 会自动归档并生成 DOI（形如 `10.5281/zenodo.1234567`）

论文中写成：

> available at https://github.com/你的用户名/sepsis-signature-transportability
> and archived at Zenodo (DOI: 10.5281/zenodo.XXXXXXX)

---

## 发布后需要改论文里的两处

仓库建好后，把论文中 `[GitHub-USERNAME]` 替换成你的实际用户名。
出现位置：

| 文件 | 段落 |
|---|---|
| `05_writing/完整投稿稿_v1.md` | Methods → Reporting and availability |
| 同上 | Declarations → Availability of data and materials |

替换后重新生成 docx / pdf 即可（或直接告诉我，我来改）。

---

## 如果不想建仓库

部分期刊允许把代码作为**补充材料**上传，论文中写：

> All analysis code is provided as Supplementary File S1.

这样做省事，但可复现性和可引用性都不如公开仓库，审稿人有时会追问。
若期刊强制要求代码链接，则必须建（方案 A/B/C 任一）。

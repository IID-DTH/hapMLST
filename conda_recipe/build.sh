#!/bin/bash
set -euo pipefail

# Conda 的安装根目录是 $PREFIX
# 我们把软件本体安装到 share/hapmlst-版本号 目录下 (这是 Bioconda 的标准做法)
INSTALL_DIR="${PREFIX}/share/${PKG_NAME}-${PKG_VERSION}"
mkdir -p "${INSTALL_DIR}"/{bin,scripts,lib}

# 复制文件
cp -r bin/* "${INSTALL_DIR}/bin/"
cp -r scripts/* "${INSTALL_DIR}/scripts/"
cp -r lib/* "${INSTALL_DIR}/lib/"

# 赋予执行权限
chmod +x "${INSTALL_DIR}/bin/hapMLST"
chmod +x "${INSTALL_DIR}/scripts/"*.sh
chmod +x "${INSTALL_DIR}/lib/"*.pl
chmod +x "${INSTALL_DIR}/lib/"*.sh

# 在 Conda 的 bin 目录下创建一个软链接，这样用户就能直接在终端敲 hapMLST 了
mkdir -p "${PREFIX}/bin"
ln -s "${INSTALL_DIR}/bin/hapMLST" "${PREFIX}/bin/hapMLST"
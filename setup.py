import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from glob import glob
from pybind11.setup_helpers import Pybind11Extension
from setuptools import setup, find_packages
from setuptools.command.build_ext import build_ext

ROOT = Path(__file__).resolve().parent
CUDA_SOURCE = ROOT / "src" / "cpp" / "cuda"
enable_cuda = os.environ.get("PYATB_ENABLE_CUDA") == "1"
libraries = [
    lib for lib in re.split(r"[\s,]+", os.environ.get("PYATB_BLAS_LIBRARIES", "openblas,lapacke"))
    if lib
]
if not libraries:
    raise ValueError("PYATB_BLAS_LIBRARIES must list at least one BLAS/LAPACK library")

include_dirs = [
    os.path.join("src", "cpp", "core"),
    os.path.join("src", "cpp", "interface_python"),
    os.path.join("eigen"),
]

blas_include = os.environ.get("PYATB_BLAS_INCLUDE_DIR")
blas_library = os.environ.get("PYATB_BLAS_LIBRARY_DIR")
if blas_include:
    include_dirs.append(blas_include)

extra_compile_args = ['-fopenmp']
extra_link_args = ['-lgomp']
if enable_cuda:
    # The CUDA archive owns native worker threads for opt-in k concurrency.
    # Keep the CPU-only wheel's existing host-link requirements unchanged.
    extra_link_args.append('-pthread')

sources = sorted(glob("src/cpp/core/*.cpp")) + sorted(glob("src/cpp/interface_python/*.cpp"))
headers = sorted(glob("src/cpp/core/*.h")) + sorted(glob("src/cpp/interface_python/*.h"))
cuda_sources = ["src/cpp/cuda/CMakeLists.txt", "src/cpp/cuda/optical_cuda.cu"]
cuda_sources += sorted(glob("src/cpp/cuda/*.h")) + sorted(glob("src/cpp/cuda/*.cuh"))


class NativeBuildExt(build_ext):
    def get_source_files(self):
        # Include the optional backend in source distributions even when the
        # source archive is made on a CPU-only build host.
        return super().get_source_files() + headers + cuda_sources

    def build_extensions(self):
        cache = Path(self.build_temp).resolve()
        cache.mkdir(parents=True, exist_ok=True)
        ext = self.extensions[0]
        config = {
            "cuda": enable_cuda,
            "blas_libraries": libraries,
            "blas_include": blas_include,
            "blas_library": blas_library,
            "cc": os.environ.get("CC"),
            "cxx": os.environ.get("CXX"),
            "cflags": os.environ.get("CFLAGS"),
            "cxxflags": os.environ.get("CXXFLAGS"),
            "ldflags": os.environ.get("LDFLAGS"),
        }
        if enable_cuda:
            config.update(self.build_cuda_library(cache, ext))

        # One Python module filename is shared between variants. Changing
        # build mode or external libs must not return an old .so or old .o
        # files from an otherwise up-to-date incremental build.
        self.build_temp = str(cache / ("with-cuda" if enable_cuda else "cpu-only"))
        marker = cache / "pyatb-native-build.json"
        config_text = json.dumps(config, sort_keys=True)
        if not marker.exists() or marker.read_text() != config_text:
            self.force = True
            self.compiler.force = True
        super().build_extensions()
        marker.write_text(config_text)

    def build_cuda_library(self, cache, ext):
        toolkit = (os.environ.get("CUDA_HOME") or os.environ.get("CUDAToolkit_ROOT")
                   or os.environ.get("CUDA_PATH"))
        nvcc = os.environ.get("CUDACXX") or (str(Path(toolkit) / "bin" / "nvcc") if toolkit else "nvcc")
        compiler_path = shutil.which(nvcc)
        if compiler_path is None or shutil.which("cmake") is None:
            raise RuntimeError("PYATB_ENABLE_CUDA=1 requires CMake and nvcc; set CUDA_HOME or CUDACXX")
        cuda_root = Path(toolkit).resolve() if toolkit else Path(compiler_path).resolve().parent.parent
        cuda_include = cuda_root / "include"
        library_dirs = [cuda_root / "lib64", cuda_root / "lib"]
        library_dirs.extend(sorted(cuda_root.glob("targets/*/lib")))
        cuda_lib = next((p for p in library_dirs if (p / "libcudart.so").is_file()), None)
        if cuda_lib is None or not (cuda_include / "cuda_runtime_api.h").is_file():
            raise RuntimeError(f"CUDA toolkit headers and shared libraries not found under {cuda_root}")
        arch = (os.environ.get("PYATB_CUDA_ARCHITECTURES")
                or os.environ.get("CMAKE_CUDA_ARCHITECTURES")
                or os.environ.get("PYATB_CUDA_ARCH") or "70")
        jobs = int(os.environ.get("PYATB_BUILD_JOBS", "1"))
        if jobs <= 0:
            raise ValueError("PYATB_BUILD_JOBS must be positive")
        host_compiler = os.environ.get("CUDAHOSTCXX")
        cmake_config = {
            "cuda_toolkit": str(cuda_root), "cuda_arch": arch,
            "nvcc": compiler_path, "cuda_host_compiler": host_compiler,
            "cxx": os.environ.get("CXX"), "cmake_generator": os.environ.get("CMAKE_GENERATOR"),
        }
        config_hash = hashlib.sha256(json.dumps(cmake_config, sort_keys=True).encode()).hexdigest()[:12]
        cmake_dir = cache / f"cuda-cmake-{config_hash}"
        cmd = [
            "cmake", "-S", str(CUDA_SOURCE), "-B", str(cmake_dir),
            "-DPYATB_ENABLE_CUDA=ON", "-DPYATB_CUDA_TESTS=OFF",
            "-DCMAKE_BUILD_TYPE=Release",
            f"-DCUDAToolkit_ROOT={cuda_root}", f"-DCMAKE_CUDA_COMPILER={compiler_path}",
            f"-DCMAKE_CUDA_ARCHITECTURES={arch}",
            f"-DCMAKE_ARCHIVE_OUTPUT_DIRECTORY={cmake_dir}",
            f"-DCMAKE_ARCHIVE_OUTPUT_DIRECTORY_RELEASE={cmake_dir}",
        ]
        if host_compiler:
            cmd.append(f"-DCMAKE_CUDA_HOST_COMPILER={host_compiler}")
        subprocess.run(cmd, check=True)
        subprocess.run(
            ["cmake", "--build", str(cmake_dir), "--config", "Release",
             "--target", "pyatb_optical_cuda", "--parallel", str(jobs)],
            check=True,
        )
        archive = str(cmake_dir / "libpyatb_optical_cuda.a")
        ext.include_dirs.append(str(cuda_include))
        ext.library_dirs.append(str(cuda_lib))
        ext.libraries.extend(["cusolver", "cublas", "cudart", "dl"])
        ext.extra_objects.append(archive)
        ext.depends.append(archive)
        return cmake_config

ext_modules = [
    Pybind11Extension(
        name="pyatb.interface_python",
        sources=sources,
        include_dirs=include_dirs,
        libraries=libraries,
        library_dirs=[blas_library] if blas_library else [],
        extra_compile_args=extra_compile_args,
        extra_link_args=extra_link_args,
        define_macros=[("PYATB_ENABLE_CUDA", "1")] if enable_cuda else [],
        depends=headers + ([os.path.relpath(CUDA_SOURCE / "optical_cuda.h", ROOT)] if enable_cuda else []),
        cxx_std=17 if enable_cuda else 0,
        language="c++",
    ),
]

# 设置默认的大版本号和是否是 release 版本
ver_default = '1.1.2'
ver_release = False           # 将此设置为 True 以标记为 release 版本

# 获取环境变量中的 commit hash 值
hash_suffix = os.getenv('HASH', '')

# 如果不是 release 版本，且没有从环境变量获取到 hash 值，则尝试从本地 Git 仓库获取
if not ver_release and not hash_suffix:
    try:
        # 获取当前的 Git commit hash
        hash_suffix = subprocess.check_output(['git', 'rev-parse', '--short', 'HEAD']).decode('utf-8').strip()
    except subprocess.CalledProcessError:
        # 如果获取失败，hash_suffix 仍然为空
        hash_suffix = ''

# 拼接版本号
# 如果是 release 版本，使用默认的大版本号
# 如果不是 release 版本，且有 hash_suffix，则生成包含 hash 的版本号
version = f"{ver_default}" if ver_release else f"{ver_default}.dev+{hash_suffix}" if hash_suffix else f"{ver_default}.dev"

# print(f"Building version check HASH: {version}")  # 打印版本号，确保它正确

with open("README.md", encoding="utf-8") as f:
    lines = f.readlines()
    long_description = "".join(lines[1:])

setup(
    name='pyatb',
    version=version,  # 使用动态版本号 with commit hash
    cmdclass={'build_ext': NativeBuildExt},
    setup_requires=["setuptools>=42", "wheel", "pybind11>=2.13"],
    license='GPL v3.0',
    description='This is the pyatb module.',
    long_description=long_description,
    long_description_content_type="text/markdown",
    author='PYATB Developer',
    author_email='jingan@mail.ustc.edu.cn',
    url='https://github.com/pyatb/pyatb',
    packages=find_packages('src'),
    package_dir={'': 'src'},
    # install_requires=['numpy >= 1.23.5', 'scipy >= 1.9.0', 'mpi4py < 4.0.0', 'matplotlib >= 3.6.0', 'ase'],
    install_requires=['numpy >= 1.17.0', 'scipy >= 1.5.0', 'mpi4py >= 3.1.0', 'matplotlib >= 2.2.2', 'ase'],
    ext_modules=ext_modules,
    entry_points={'console_scripts': [
        'pyatb = pyatb.main:main',
        'pyatb_input = pyatb.easy_use.input_generator:main'
    ]}
)

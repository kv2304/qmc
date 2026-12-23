from pybind11.setup_helpers import Pybind11Extension, build_ext
from setuptools import setup

setup(
    name="qmc",
    version="0.1.0",
    packages=["qmc"],
    install_requires=["numpy"],
    ext_modules=[
        Pybind11Extension(
            "qmc._engine",
            ["src/bindings.cpp"],
            depends=["src/engine.hpp", "src/hydrogen.hpp"],
            cxx_std=17,
            extra_compile_args=["-O3"],
        )
    ],
    cmdclass={"build_ext": build_ext},
)

# Third-party software in SolverStudio-AllInOne.exe

SolverStudio's all-in-one program bundles the components below. Each keeps its own licence; the texts ship
inside the program (unpacked to `%LOCALAPPDATA%\SolverStudio\pkg\<id>\`) and in this repository
(`packaging/licenses/`). Source code of each component is at the address given.

## Solvers

| Component | Licence | Licence text | Source |
|---|---|---|---|
| SU2 8.6.0 (Windows build) | GNU Lesser General Public License v2.1 | packaging/licenses/SU2_LICENSE.md (from github.com/su2code/SU2, LICENSE.md) | https://github.com/su2code/SU2 |
| OpenCourant (continuation of OpenRadioss) | GNU Affero General Public License v3 or later (its COPYRIGHT.md) | packaging/licenses/OpenCourant_COPYRIGHT.md, packaging/licenses/OpenCourant_AGPL-3.0.txt (gnu.org); third-party library licences in solvers/OpenCourant/licenses | the OpenCourant project (see its COPYRIGHT.md) |
| Elmer FEM (CSC, Windows build without GUI / MPI) | GNU GPL v2 / LGPL v2.1 (the build's own license_texts) | solvers/Elmer/share/elmersolver/license_texts | https://github.com/ElmerCSC/elmerfem |

## Python 3.12.10 (Python Software Foundation License) and its packages

Licences as each package's own metadata states them.

| Package | Version | Licence | Home |
|---|---|---|---|
| about-time | 4.2.1 | MIT | https://github.com/rsalmei/about-time |
| alive-progress | 3.3.0 | MIT | https://github.com/rsalmei/alive-progress |
| annotated-types | 0.8.0 | MIT | https://github.com/annotated-types/annotated-types |
| anytree | 2.13.0 | Apache-2.0 | https://github.com/c0fec0de/anytree |
| asttokens | 3.0.2 | Apache 2.0 | https://github.com/gristlabs/asttokens |
| attrs | 26.1.0 | MIT | - |
| autograd | 1.9.1 | MIT | https://github.com/HIPS/autograd |
| black | 26.12.0 | MIT | https://github.com/psf/black |
| cantera | 3.2.0 | BSD-3-Clause | https://cantera.org |
| casadi | 3.8.1 | GNU Lesser General Public License v3 or later (LGPLv3+) | http://casadi.org |
| ccp-performance | 0.5.3 | Apache-2.0 | https://github.com/petrobras/ccp |
| cea | 3.3.4 | Apache-2.0 | - |
| certifi | 2026.11.20 | MPL-2.0 | https://github.com/certifi/python-certifi |
| cffi | 2.1.1 | MIT-0 | https://github.com/python-cffi/cffi |
| charset-normalizer | 3.5.3 | MIT | - |
| click | 8.5.1 | BSD-3-Clause | https://github.com/pallets/click/ |
| cloudpickle | 3.1.3 | BSD-3-Clause | https://github.com/cloudpipe/cloudpickle |
| cma | 4.6.0 | BSD-3-Clause | https://github.com/CMA-ES/pycma |
| colorama | 0.4.6 | BSD License | https://github.com/tartley/colorama |
| comm | 0.2.3 | BSD License | https://github.com/ipython/comm |
| contourpy | 1.4.0 | BSD-3-Clause | https://github.com/contourpy/contourpy |
| control | 0.10.2 | BSD-3-Clause | https://python-control.org |
| CoolProp | 8.1.0 | MIT | https://www.coolprop.org |
| cryptography | 51.0.1 | Apache-2.0 OR BSD-3-Clause | https://github.com/pyca/cryptography |
| ctREFPROP | 0.10.5 | see the package (no licence field in its metadata) | https://github.com/usnistgov/REFPROP-wrappers |
| cycler | 0.12.1 | BSD License | https://matplotlib.org/cycler/ |
| cyclopts | 5.7.3 | Apache-2.0 | https://github.com/BrianPugh/cyclopts |
| Deprecated | 3.0.1 | MIT | https://github.com/laurent-laporte-pro/deprecated |
| deprecation | 2.1.0 | Apache 2 | http://deprecation.readthedocs.io/ |
| distro | 1.9.0 | Apache License, Version 2.0 | https://github.com/python-distro/distro |
| docstring_parser | 0.18.0 | MIT | https://github.com/rr-/docstring_parser |
| drjit | 1.5.0 | BSD License | https://github.com/mitsuba-renderer/drjit |
| et_xmlfile | 2.0.0 | MIT | https://foss.heptapod.net/openpyxl/et_xmlfile |
| executing | 2.3.0 | MIT | https://github.com/alexmojaki/executing |
| exudyn | 1.14.6 | LicenseRef-EXUDYN-General-License | https://github.com/jgerstmayr/EXUDYN |
| fatpack | 0.7.8 | ISC License (ISCL) | https://github.com/gunnstein/fatpack |
| flatbuffers | 25.12.19 | Apache 2.0 | https://google.github.io/flatbuffers/ |
| flexcache | 0.3 | BSD | https://github.com/hgrecco/flexcache |
| flexparser | 0.4 | BSD-3-Clause | https://github.com/hgrecco/flexparser |
| fonttools | 4.69.1 | MIT | http://github.com/fonttools/fonttools |
| gmsh | 4.15.2 | GPLv2+ | https://gmsh.info |
| google-ai-generativelanguage | 0.6.15 | Apache 2.0 | https://github.com/googleapis/google-cloud-python/tree/main/packages/google-ai-generativelanguage |
| google-api-core | 2.33.0 | Apache 2.0 | https://github.com/googleapis/google-cloud-python/tree/main/packages/google-api-core |
| google-api-python-client | 2.203.0 | Apache 2.0 | https://github.com/googleapis/google-api-python-client/ |
| google-auth | 2.63.3 | Apache 2.0 | https://github.com/googleapis/google-cloud-python/tree/main/packages/google-auth |
| google-auth-httplib2 | 0.4.4 | Apache 2.0 | https://github.com/googleapis/google-cloud-python/tree/main/packages/google-auth-httplib2 |
| google-generativeai | 0.8.6 | Apache 2.0 | https://github.com/google/generative-ai-python |
| googleapis-common-protos | 1.75.0 | Apache 2.0 | https://github.com/googleapis/google-cloud-python/tree/main/packages/googleapis-common-protos |
| graphemeu | 0.7.2 | see the package (no licence field in its metadata) | https://github.com/timendum/grapheme |
| grpcio | 1.86.0 | Apache-2.0 | https://grpc.io |
| grpcio-status | 1.71.2 | Apache License 2.0 | https://grpc.io |
| h5py | 3.16.0 | BSD-3-Clause | https://www.h5py.org/ |
| httplib2 | 0.32.1 | MIT | https://github.com/httplib2/httplib2 |
| idna | 3.21 | BSD-3-Clause | https://github.com/kjd/idna |
| ImageIO | 2.38.2 | BSD-2-Clause | https://github.com/imageio/imageio |
| imageio-ffmpeg | 0.8.2 | BSD-2-Clause | https://github.com/imageio/imageio-ffmpeg |
| ipykernel | 7.4.0 | BSD-3-Clause | https://ipython.org |
| ipython | 9.19.1 | BSD-3-Clause | https://ipython.org |
| ipython_pygments_lexers | 1.2.0 | BSD-3-Clause | https://github.com/ipython/ipython-pygments-lexers |
| ipywidgets | 8.1.9 | BSD 3-Clause License | http://jupyter.org |
| jedi | 0.20.1 | MIT | https://github.com/davidhalter/jedi |
| joblib | 1.6.0 | BSD-3-Clause | https://joblib.readthedocs.io |
| json-tricks | 3.17.3 | Revised BSD License (LICENSE.txt) | https://github.com/mverleg/pyjson_tricks |
| jupyter_client | 8.10.0 | BSD License | https://jupyter.org |
| jupyter_core | 5.9.1 | BSD-3-Clause | https://jupyter.org |
| jupyterlab_widgets | 3.0.17 | BSD License | https://github.com/jupyter-widgets/ipywidgets |
| kiwisolver | 1.5.1 | BSD License | https://github.com/nucleic/kiwi |
| KratosConstitutiveLawsApplication | 10.4.4 | BSD-4-Clause | - |
| KratosContactStructuralMechanicsApplication | 10.4.4 | BSD-4-Clause | - |
| KratosConvectionDiffusionApplication | 10.4.4 | BSD-4-Clause | - |
| KratosLinearSolversApplication | 10.4.4 | BSD-4-Clause | - |
| KratosMultiphysics | 10.4.4 | BSD-4-Clause | - |
| KratosStructuralMechanicsApplication | 10.4.4 | BSD-4-Clause | - |
| llvmlite | 0.50.0 | BSD-2-Clause AND Apache-2.0 WITH LLVM-exception | http://llvmlite.readthedocs.io |
| magpylib | 6.3.0 | BSD-3-Clause | https://github.com/magpylib/magpylib |
| Markdown | 3.11.4 | BSD-3-Clause | https://Python-Markdown.github.io/ |
| markdown-it-py | 4.3.0 | MIT License | https://github.com/executablebooks/markdown-it-py |
| matplotlib | 3.11.2 | Python Software Foundation License | https://matplotlib.org |
| matplotlib-inline | 0.2.2 | BSD-3-Clause | https://github.com/ipython/matplotlib-inline |
| mdurl | 0.1.2 | MIT License | https://github.com/executablebooks/mdurl |
| meshio | 5.3.5 | MIT License | https://github.com/nschloe/meshio |
| methodtools | 0.4.7 | BSD 2-Clause License | https://github.com/youknowone/methodtools |
| mitsuba | 3.9.1 | BSD License | https://github.com/mitsuba-renderer/mitsuba3 |
| moocore | 0.3.2 | LGPL-2.1-or-later | https://multi-objective.github.io/moocore/python/ |
| mpmath | 1.3.0 | BSD | http://mpmath.org/ |
| mypy_extensions | 1.2.0 | MIT | https://github.com/python/mypy_extensions |
| narwhals | 2.30.0 | MIT | https://github.com/narwhals-dev/narwhals |
| nest-asyncio2 | 1.7.4 | BSD | https://github.com/Chaoses-Ib/nest-asyncio2 |
| networkx | 3.7 | BSD-3-Clause | https://networkx.org/ |
| nlopt | 2.11.0 | MIT | - |
| numba | 0.68.1 | BSD | https://numba.pydata.org |
| numpy | 2.5.5 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | https://numpy.org |
| onnxruntime | 1.32.0 | MIT License | https://onnxruntime.ai |
| openmdao | 3.45.2 | Apache-2.0 | http://openmdao.org |
| openpyxl | 3.1.5 | MIT | https://openpyxl.readthedocs.io |
| opticalglass | 2.0.2 | BSD-3-Clause | https://github.com/mjhoptics/opticalglass |
| optiland | 0.6.3 | MIT License | https://github.com/optiland/optiland |
| packaging | 26.4 | Apache-2.0 OR BSD-2-Clause | https://github.com/pypa/packaging |
| pandas | 3.1.2 | BSD-3-Clause | https://pandas.pydata.org |
| parsimonious | 0.11.0 | MIT | https://github.com/erikrose/parsimonious |
| parso | 0.8.7 | MIT | https://github.com/davidhalter/parso |
| pathspec | 1.1.1 | Mozilla Public License 2.0 (MPL 2.0) | https://github.com/cpburnz/python-pathspec |
| pillow | 13.0.0 | MIT-CMU | https://python-pillow.org |
| Pint | 0.26.2 | BSD-3-Clause | https://github.com/hgrecco/pint |
| platformdirs | 4.14.9 | MIT | https://github.com/tox-dev/platformdirs |
| plotly | 7.2.0 | MIT | https://plotly.com/python/ |
| pooch | 1.9.0 | BSD-3-Clause | https://github.com/fatiando/pooch |
| posthog | 8.13.0 | MIT | https://github.com/posthog/posthog-python |
| prettytable | 3.19.0 | BSD-3-Clause | https://github.com/prettytable/prettytable |
| prompt_toolkit | 3.0.53 | BSD License | https://github.com/prompt-toolkit/python-prompt-toolkit |
| proto-plus | 1.28.2 | Apache 2.0 | https://github.com/googleapis/google-cloud-python |
| protobuf | 5.29.6 | 3-Clause BSD License | https://developers.google.com/protocol-buffers/ |
| psutil | 7.2.2 | BSD-3-Clause | https://github.com/giampaolo/psutil |
| pure_eval | 0.2.4 | MIT | http://github.com/alexmojaki/pure_eval |
| pyamg | 5.4.1 | MIT License | https://github.com/pyamg/pyamg |
| pyarrow | 26.0.1 | Apache-2.0 | https://arrow.apache.org/ |
| pyasn1 | 0.6.5 | BSD-2-Clause | https://github.com/pyasn1/pyasn1 |
| pyasn1_modules | 0.4.2 | BSD | https://github.com/pyasn1/pyasn1-modules |
| pybamm | 26.11.0.1 | BSD License | https://pybamm.org |
| pybammsolvers | 0.13.0 | see the package (no licence field in its metadata) | - |
| pycparser | 3.12 | BSD-3-Clause | https://github.com/eliben/pycparser |
| pydantic | 2.14.4 | MIT | https://github.com/pydantic/pydantic |
| pydantic_core | 2.50.5 | MIT | https://github.com/pydantic/pydantic |
| Pygments | 2.21.0 | BSD-2-Clause | https://pygments.org |
| pylife | 2.3.1 | Apache-2 | https://github.com/boschresearch/pylife/ |
| pymoo | 0.6.2 | Apache-2.0 | https://pymoo.org |
| pymupdf | 2.2 | Dual Licensed - GNU AFFERO GPL 3.0 or Artifex Commercial License | https://github.com/pymupdf/pymupdf |
| pymupdf4llm | 2.2 | see the package (no licence field in its metadata) | - |
| pymupdf_layout | 2.2 | see the package (no licence field in its metadata) | - |
| pyparsing | 3.3.3 | MIT | https://github.com/pyparsing/pyparsing/ |
| PySide6 | 6.12.1 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| PySide6_Addons | 6.12.1 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| PySide6_Essentials | 6.12.1 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| PySide6_Pdf | 6.12.1.140 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| PySide6_WebEngine | 6.12.1.140 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| python-dateutil | 4.0.0 | BSD-3-Clause | https://github.com/dateutil/dateutil |
| pytokens | 0.4.1 | MIT License | https://github.com/tusharsadhwani/pytokens |
| pyvista | 0.49.3 | MIT | https://github.com/pyvista/pyvista |
| pyvista-validation | 0.2.2 | MIT | https://github.com/pyvista/pyvista-validation |
| pyvistaqt | 0.14.1 | MIT | https://github.com/pyvista/pyvistaqt |
| pywin32 | 312 | PSF | https://github.com/mhammond/pywin32 |
| PyYAML | 6.0.4 | MIT | https://pyyaml.org/ |
| pyzmq | 27.3.0 | BSD-3-Clause | https://pyzmq.readthedocs.org |
| QDarkStyle | 3.2.3 | MIT | https://github.com/ColinDuquesnoy/QDarkStyleSheet |
| qtconsole | 5.7.2 | BSD | http://jupyter.org |
| QtPy | 2.4.3 | MIT | https://github.com/spyder-ide/qtpy |
| rayoptics | 0.9.10 | BSD 3 Clause | https://github.com/mjhoptics/ray-optics |
| regex | 2026.12.2 | Apache-2.0 AND CNRI-Python | https://github.com/mrabarnett/mrab-regex |
| requests | 2.34.2 | Apache-2.0 | https://github.com/psf/requests |
| rich | 15.0.0 | MIT | https://github.com/Textualize/rich |
| rich-rst | 2.2.0 | MIT | https://github.com/wasi-master/rich-rst |
| ross-rotordynamics | 3.0.0 | Apache Software License | https://ross.readthedocs.io/ |
| ruamel.yaml | 0.19.1 | MIT | https://sourceforge.net/p/ruamel-yaml/code/ci/default/tree/ |
| scikit-fem | 12.0.2 | BSD License | - |
| scikit-learn | 1.9.1 | BSD-3-Clause | https://scikit-learn.org |
| scipy | 1.18.1 | BSD License | https://scipy.org/ |
| scooby | 0.12.1 | MIT | https://github.com/banesullivan/scooby |
| seaborn | 0.13.2 | BSD License | https://github.com/mwaskom/seaborn |
| shiboken6 | 6.12.1 | LGPL-3.0-only OR GPL-2.0-only OR GPL-3.0-only | https://pyside.org |
| six | 1.17.0 | MIT | https://github.com/benjaminp/six |
| stack-data | 0.6.3 | MIT | http://github.com/alexmojaki/stack_data |
| sympy | 1.14.0 | BSD | https://sympy.org |
| tabulate | 0.10.0 | MIT | https://github.com/astanin/python-tabulate |
| threadpoolctl | 3.8.0 | BSD-3-Clause | https://github.com/joblib/threadpoolctl |
| toml | 0.10.2 | MIT | https://github.com/uiri/toml |
| tornado | 6.6.2 | Apache-2.0 | http://www.tornadoweb.org/ |
| tqdm | 4.70.1 | MPL-2.0 AND MIT | https://tqdm.github.io |
| traitlets | 5.16.1 | BSD License | https://github.com/ipython/traitlets |
| transforms3d | 0.4.2 | BSD license | http://github.com/matthew-brett/transforms3d |
| typing-inspection | 0.4.5 | MIT | https://github.com/pydantic/typing-inspection |
| typing_extensions | 4.16.0 | PSF-2.0 | https://github.com/python/typing_extensions |
| tzdata | 2026.6 | Apache-2.0 | https://github.com/python/tzdata |
| uritemplate | 4.2.0 | BSD 3-Clause OR Apache-2.0 | https://uritemplate.readthedocs.org |
| urllib3 | 2.8.0 | MIT | - |
| vtk | 9.7.2 | BSD | https://vtk.org |
| wcwidth | 0.9.6 | MIT License | https://github.com/jquast/wcwidth |
| widgetsnbextension | 4.0.16 | BSD 3-Clause License | http://jupyter.org |
| wirerope | 1.0.0 | BSD 2-Clause License | https://github.com/youknowone/wirerope |
| wrapt | 2.5.2 | BSD-2-Clause | https://github.com/GrahamDumpleton/wrapt |
| xlrd | 2.0.2 | BSD | http://www.python-excel.org/ |
| xlsxwriter | 3.3.5 | BSD-2-Clause | https://github.com/jmcnamara/XlsxWriter |
| xlwings | 0.37.16 | BSD 3-clause | https://www.xlwings.org |
| ZemaxGlass | 2.0.1 | MIT | https://github.com/nzhagen/zemaxglass |
| zmxtools | 0.1.5 | AGPL3 | https://github.com/tttom/zmxtools |

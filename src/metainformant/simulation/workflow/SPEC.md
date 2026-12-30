# Specification: workflow

## 🎯 Scope
Simulation workflow sub-package.

## 🧱 Architecture
- **Dependency Level**: Domain
- **Component Type**: Source Code

## 💾 Data Structures
- **Modules**: 2 Python modules
- **Key Concepts**: Refer to Pydantic models in source.

## 🔌 API Definition
### Exports
- `__init__.py`
- `workflow.py`

`calibrate_simulation_parameters` requires a `fitness_function` keyword argument
that scores a parameter dictionary against the supplied target. The function
raises `ValueError` before sampling when the scorer is omitted or `None`.

# Tests Directory

This directory contains the comprehensive test suite for METAINFORMANT, organized by module and functionality.

## Test Organization

### Module-Based Tests
Tests are organized to mirror the source code structure:

```
tests/
 core/test_core_*.py # Core infrastructure tests
 dna/test_dna_*.py # DNA analysis tests
 rna/test_rna_*.py # RNA workflow tests
 protein/test_protein_*.py # Protein analysis tests
 math/test_math_*.py # Mathematical biology tests
 simulation/test_simulation_*.py # Simulation tests
 visualization/test_visualization_*.py # Visualization tests
 integration/test_*.py # Cross-cutting and integration tests
```

### Test Data (`data/`)
Organized test fixtures and sample data by domain.

## Running Tests

### All Tests
```bash
# Run complete test suite
uv run pytest tests/ -v

# With coverage reporting
uv run pytest tests/ --cov=src/metainformant --cov-report=html
```

### Module-Specific Tests
```bash
# Core infrastructure
uv run pytest tests/core/test_core_*.py

# DNA analysis
uv run pytest tests/dna/test_dna_*.py

# RNA workflows
uv run pytest tests/rna/test_rna_*.py
```

## Test Development Guidelines

### Writing Tests
```python
def test_function_expected_behavior(tmp_path: Path) -> None:
    """Test description following repository style."""
    # Arrange: Set up test data and preconditions
    input_data = prepare_test_data()

    # Act: Execute the function under test
    result = module_under_test.function(input_data)

    # Assert: Verify expected behavior
    assert result.property == expected_value
    assert validates_result(result)
```

### Test Naming Conventions
- **File**: `test_{domain}_{module}.py` or `test_{domain}_{module}_{aspect}.py`
- **Function**: `test_{function_name}_{expected_behavior}`
- **Class**: `Test{ClassName}` for class-based tests

### Test Best Practices
- **Isolation**: Each test should be independent
- **Clarity**: Clear test names and assertions
- **Coverage**: Test both success and failure cases
- **Documentation**: Include docstrings explaining test purpose
- **Fixtures**: Use pytest fixtures for shared test data

## Related Documentation

- See individual module README files for module-specific testing details
- See `REAL_IMPLEMENTATION_TESTING_POLICY.md` for testing philosophy and guidelines
- See main project documentation for development workflow
- See `scripts/package/test.sh` for test execution tooling

This test suite ensures the reliability, correctness, and performance of all METAINFORMANT functionality.

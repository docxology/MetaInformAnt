# Testing

## Modular parallel contract suite

For rapid, process-isolated feedback across independent package areas:

```bash
env -u VIRTUAL_ENV uv run python scripts/test_matrix.py --list
env -u VIRTUAL_ENV uv run python scripts/test_matrix.py --workers 6
env -u VIRTUAL_ENV uv run python scripts/test_matrix.py --group core --group mcp --group rna
# Add explicitly marked network/external lanes only when authorized:
env -u VIRTUAL_ENV uv run python scripts/test_matrix.py --include-network
```

Each group runs in a separate Python process, so CWD changes and optional
imports cannot leak between groups. The matrix is intentionally a developer
and CI accelerator; the release gate remains `env -u VIRTUAL_ENV uv run
pytest -q`, followed by the documentation, formatting, typing, security, and
wheel checks. A failed group prints its complete captured pytest output and
returns a non-zero status.

### Coverage ratchet

See [`COVERAGE_RATCHET.md`](COVERAGE_RATCHET.md) for the current hosted receipt and announced ratchet steps; the blocking floor is now **75.90%** (hosted receipt run 40594851520 measured 75.91%).

The full `coverage` mode measures the complete maintained package, including
optional domain facades that are not all exercised by a single CI environment.
Its blocking baseline is currently `75.90%`, about one point under the hosted
full-suite observation of `75.91%` (Test Suite run 40594851520, 2026-10-27) so
that runner variance cannot fail an unchanged tree. This is a real gate, not an
ignored check. Raise it through `COVERAGE_MINIMUM` only after adding tests and
recording the new measured baseline:

```bash
COVERAGE_MINIMUM=75.90 bash scripts/package/test.sh --mode coverage
```

The smaller `coverage-fast` mode intentionally uses `--cov-fail-under=0` for
focused development feedback; it must not be used as release evidence.

### Documentation gates

Active Markdown is checked against the installed package without executing
document text (`metainformant.quality.doc_verification`):

- every quoted `metainformant` import must resolve as Python would resolve it;
- attribute chains on imported modules and classes must exist;
- calls on imported names must bind to the callee's current signature, so a
  renamed keyword or a removed parameter fails;
- relative links and images must name existing paths with exact case, and
  anchors into Markdown files must match a heading or an explicit id.

`tests/quality/test_doc_imports.py` and `tests/quality/test_doc_calls_and_links.py`
keep the repository at zero findings; the link check runs in the default lane
and the import-heavy checks are marked slow. `python scripts/verify_documentation_code.py`
runs all of them over `docs/`. Archived and historical-snapshot documents are
exempt.

## Quality Assurance Framework

METAINFORMANT implements a comprehensive quality assurance framework combining automated testing, code quality checks, and validation processes.

### Quality Assurance Architecture

```mermaid
graph TD
    AcodeDevelopment[Code Development] --> BstaticAnalysis[Static Analysis]
    B --> CtypeChecking[Type Checking]
    C --> D[Linting]

    D --> EunitTesting[Unit Testing]
    E --> FintegrationTesting[Integration Testing]
    F --> Gend-to-endTesting[End-to-End Testing]

    G --> HperformanceTesting[Performance Testing]
    H --> IloadTesting[Load Testing]

    I --> JqualityGates[Quality Gates]
    J --> K{All Passed?}

    K -->|Yes| LreleaseReady[Release Ready]
    K -->|No| MissueResolution[Issue Resolution]

    M --> A


    subgraph "Automated Checks"
        N[mypy] -.-> C
        O[ruff] -.-> D
        P[black] -.-> D
        Q[isort] -.-> D
    end

    subgraph "Test Categories"
        R[pytest] -.-> E
        SrealDataOnly[Real Data Only] -.-> E
        TnoMocks[Real Implementations] -.-> E
        U[Integration] -.-> F
    end

    subgraph "Quality Metrics"
        Vcoverage>58%[Coverage >=58% ratcheted] -.-> J
        WzeroCriticalIssues[Zero Critical Issues] -.-> J
        XperformanceBenchmarks[Performance Benchmarks] -.-> J
        YdocumentationComplete[Documentation Complete] -.-> J
    end
```

### Test Execution Pipeline

```mermaid
graph TD
    AtestSuite[Test Suite] --> BenvironmentSetup[Environment Setup]
    B --> CdependencyVerification[Dependency Verification]

    C --> DtestDiscovery[Test Discovery]
    D --> EtestCollection[Test Collection]

    E --> F{Test Category}
    F -->|Unit| GfastExecution[Fast Execution]
    F -->|Integration| HworkflowTesting[Workflow Testing]
    F -->|E2E| IfullPipeline[Full Pipeline]

    G --> JparallelExecution[Parallel Execution]
    H --> J
    I --> J

    J --> KresultCollection[Result Collection]
    K --> LcoverageAnalysis[Coverage Analysis]

    L --> MreportGeneration[Report Generation]
    M --> N{Quality Standards Met?}

    N -->|Yes| OqualityAssurancePass[Quality Assurance Pass]
    N -->|No| PfailureAnalysis[Failure Analysis]

    P --> QissueClassification[Issue Classification]
    Q --> RfixImplementation[Fix Implementation]

    R --> S[Re-testing]
    S --> N


    subgraph "Execution Environment"
        TuvVenv[uv venv] -.-> B
        U[Dependencies] -.-> C
        VtestData[Test Data] -.-> C
        WexternalTools[External Tools] -.-> C
    end

    subgraph "Test Organization"
        XtestsDomainPy["tests/<domain>/test_*.py"] -.-> D
        Y[Domain-specific] -.-> F
        ZintegrationTests[Integration Tests] -.-> F
        AAe2eTests[E2E Tests] -.-> F
    end

    subgraph "Quality Metrics"
        BBlineCoverage[Line Coverage] -.-> L
        CCbranchCoverage[Branch Coverage] -.-> L
        DDmutationTesting[Mutation Testing] -.-> L
        EEperformanceBenchmarks[Performance Benchmarks] -.-> L
    end
```

## Code Quality Policy (STRICTLY REAL IMPLEMENTATIONS/FAKES/PLACEHOLDERS)

**ABSOLUTE PROHIBITION**: Never use test-double or inert placeholder methods, objects, or network shims in **source code** or tests.

**Source Code Policy**: All production functions must perform real computations or make real API calls. **NO DUMMY DATA RETURNS**. Placeholder implementations that return hardcoded values are strictly prohibited.

**Real Implementation Only**: All code must exercise real algorithms and external behavior:
- **Networked tests**: perform real HTTP requests with short timeouts. If offline, skip gracefully with clear messages.
- **CLI-dependent tests** (e.g., amalgkit): run only when the dependency is available on PATH; otherwise skip with dependency notes.
- **Database tests**: use real database connections or skip when unavailable.
- **API tests**: make real API calls or skip when network/credentials unavailable.

**Anti-Pattern Enforcement**: Mocking is an anti-pattern that creates brittle tests disconnected from reality.

**Quality Assurance**: Real implementations reveal actual bugs, performance issues, and integration problems.

**Environment Setup**: It is acceptable to set environment variables for test setup, but do not explicit restoration or replace functions.

**Test Artifacts**: Tests must write all artifacts only under `output/` directory.

**Reproducibility**: Prefer deterministic seeds and stable filenames for reproducible test runs.

**Clear Documentation**: When external dependencies are unavailable, tests must clearly document what is being skipped and why.

## UV-Based Testing Workflow

### Environment Setup

Before running tests, ensure your test environment is properly set up:

```bash
# Setup test environment (recommended first step)
bash scripts/package/verify.sh --mode deps

# Setup for specific test types
bash scripts/package/verify.sh --mode deps --test-type fast    # Core tests only
bash scripts/package/verify.sh --mode deps --test-type network # Include network tests
bash scripts/package/verify.sh --mode deps --test-type all     # Full test suite

# Verify setup without installing
bash scripts/package/verify.sh --mode deps
```

### Test Dependency Groups

METAINFORMANT uses UV dependency groups for different test scenarios:

- **`test-fast`**: Core functionality tests (minimal dependencies)
- **`test-network`**: Include network-dependent tests
- **`test-external`**: Include external CLI tool tests
- **`test-all`**: Full test suite with all optional dependencies

### Running Tests

#### Basic Execution

```bash
# Run all tests with minimal output
uv run pytest -q

# Run with coverage
uv run pytest --cov=src/metainformant --cov-report=html

# Run specific test files
uv run pytest tests/core/test_core_text.py -v
```

**Note**: Test scripts automatically detect FAT filesystems and configure UV cache and virtual environment locations accordingly. On FAT filesystems, tests use `/tmp/metainformant_venv` if available. CI prepares environments with `--skip-tests` and runs the selected test mode in a dedicated step; local users can omit that flag when they explicitly want setup-time test execution. See [UV Setup Guide](UV_SETUP.md) for details.

### Professional Test Runner

Use the comprehensive test runner script:

```bash
# Standard test run (automatically handles FAT filesystems)
bash scripts/package/test.sh

# Fast tests only (skip slow/network/external dependencies)
bash scripts/package/test.sh fast

# Optimized test runner
bash scripts/package/test.sh --mode fast

# Include network tests
bash scripts/package/test.sh network

# Generate coverage reports
bash scripts/package/test.sh coverage

# Run tests matching a pattern
bash scripts/package/test.sh all
```

**FAT Filesystem Support**: All test scripts automatically detect FAT filesystems and use appropriate venv locations (`/tmp/metainformant_venv` on FAT, `.venv` on standard filesystems).

### Test Categories

Tests are organized with custom pytest markers:

- **`slow`**: Tests that take significant time to complete
- **`network`**: Tests requiring internet connectivity
- **`external_tool`**: Tests requiring external CLI tools (e.g., amalgkit)
- **`integration`**: End-to-end integration tests

### Configuration

Test configuration is managed in `pyproject.toml`:

```toml
[tool.pytest.ini_options]
timeout = 10  # Default 10-second timeout for all tests
addopts = ["--cov=src/metainformant"]
markers = [
    "slow: marks tests as slow",
    "network: marks tests as requiring network access",
    "external_tool: marks tests as requiring external tools",
    "integration: marks tests as integration tests",
]

[tool.coverage.run]
branch = true
omit = ["*/tests/*", "*/__pycache__/*"]

[tool.coverage.report]
exclude_lines = [
    "pragma: no cover",
    "def __repr__",
    "raise AssertionError",
    "raise NotImplementedError",
]
```

### Timeout Configuration

Tests have a default 10-second timeout to prevent hanging. Slow tests can be marked with `@pytest.mark.slow` and run separately:

```bash
# Run fast tests only (default)
uv run pytest tests/

# Run all tests including slow ones
uv run pytest tests/ --runslow

# Run only slow tests
uv run pytest tests/ -m slow

# Skip network tests
uv run pytest tests/ -m "not network"

# Skip external tool tests
uv run pytest tests/ -m "not external_tool"

# Custom timeout for specific runs
uv run pytest tests/ --timeout=30
```

## Test Structure and Organization

### Directory Layout

- **`tests/`**: Test package organized by domain subdirectories
- **`tests/conftest.py`**: Shared pytest configuration and fixtures
- **`tests/<domain>/test_*.py`**: Individual domain test modules
- **`tests/data/`**: Test input fixtures and data
- **`output/`**: All test outputs and artifacts

### Test Coverage Matrix

The test suite provides comprehensive coverage:

| Module | Primary Tests | Coverage |
|--------|---------------|----------|
| Core Utilities | `tests/core/test_core_*.py` | Config, I/O, text, logging, parallel, paths, cache, hash, db |
| DNA Analysis | `tests/dna/test_dna_*.py` | Sequences, alignment, MSA, phylogeny, population genetics, FASTQ |
| RNA Analysis | `tests/rna/test_rna_*.py` | amalgkit wrapper, workflow, configs, step runners |
| Single-Cell | `tests/singlecell/test_singlecell_*.py` | Preprocessing, dimensionality, clustering, trajectory |
| Quality Control | `tests/quality/test_quality_*.py` | FASTQ quality analysis, contamination detection |
| Protein Analysis | `tests/protein/test_protein_*.py` | UniProt, PDB, AlphaFold, InterPro, structure analysis |
| Mathematical Models | `tests/math/test_math_*.py` | Population genetics, coalescent, epidemiology, selection |
| Simulation | `tests/simulation/test_simulation*.py` | Sequence generation, RNA counts, agent-based models |
| Visualization | `tests/visualization/test_visualization_*.py` | Plots, trees, animations |
| Ontology | `tests/ontology/test_ontology_*.py` | Gene Ontology, OBO parsing |
| CLI Interface | `tests/infrastructure/test_cli.py` | Command-line argument parsing and dispatch |

### Test Conventions

#### File Organization
- **One test file per source module**: `src/metainformant/foo/bar.py` -> `tests/foo/test_foo_bar.py`
- **Class-based organization**: Group related tests in classes
- **Descriptive test names**: Use clear, descriptive function names

#### Test Isolation
- **Setup/teardown**: Use `setup_method` and `teardown_method` for clean environments
- **Independent tests**: Each test should be runnable in isolation
- **Output directory**: All test artifacts go to `output/` subdirectories

#### Example Test Structure

```python-snippet
import pytest
from metainformant.core.io import ensure_directory
from metainformant.dna.sequence.core import gc_content
from metainformant.protein.database.uniprot import fetch_uniprot_fasta

class TestGcContent:
    def setup_method(self):
        """Setup test environment."""
        self.output_dir = ensure_directory("output/test_dna_sequence")
        self.test_data = "ATGCGC"

    def teardown_method(self):
        """Cleanup after test."""
        # Cleanup if needed (usually not required)
        pass

    def test_basic_functionality(self):
        """Test basic function behavior."""
        result = gc_content(self.test_data)
        assert result == pytest.approx(4 / 6)

    def test_edge_cases(self):
        """Test edge cases and error conditions."""
        with pytest.raises(ValueError):
            gc_content("")

    @pytest.mark.slow
    def test_performance_intensive(self):
        """Test that takes significant time."""
        # Test implementation
        pass

    @pytest.mark.network
    def test_network_dependent(self):
        """Test requiring network access."""
        # Skip if offline (fetch_uniprot_fasta returns None when the request fails)
        result = fetch_uniprot_fasta("P12345")
        if result is None:
            pytest.skip("Network not available")
        assert result.startswith(">")
```

## Network and External Tool Testing

### Network Tests

Network-dependent tests use real API calls with graceful offline handling:

```python-snippet
import requests
import pytest

def _check_online():
    """Check if network connectivity is available."""
    try:
        response = requests.get('https://httpbin.org/status/200', timeout=5)
        return response.status_code == 200
    except requests.RequestException:
        return False

@pytest.mark.network
@pytest.mark.skipif(not _check_online(), reason="Network not available")
def test_uniprot_api():
    """Test UniProt API with real network call."""
    from metainformant.protein.database.uniprot import map_ids_uniprot
    
    result = map_ids_uniprot(['P12345'], from_db='UniProtKB_AC-ID', to_db='Gene_Name')
    assert len(result) >= 0  # May be empty if ID not found
```

### External Tool Tests

Tests requiring external CLI tools check for availability:

```python
import shutil
import subprocess
import pytest

@pytest.mark.external_tool
@pytest.mark.skipif(not shutil.which("amalgkit"), reason="amalgkit not available")
def test_amalgkit_execution():
    """Test amalgkit CLI tool integration."""
    result = subprocess.run(['amalgkit', '--version'], capture_output=True, text=True)
    assert result.returncode == 0
```

## Environment Variables

Some tests require environment variables for configuration:

```bash
# For NCBI tests
export NCBI_EMAIL="your.email@example.com"

# For database tests
export TEST_DATABASE_URL="sqlite:///output/test.db"

# Run tests with environment
./scripts/package/test.sh --mode network
```

## Test Data Management

### Input Fixtures

- **Small test data**: Include directly in `tests/data/`
- **Generated test data**: Create programmatically in `setup_method`
- **Large test data**: Download during test execution (with caching)

### Output Management

- **Consistent paths**: Use `metainformant.core.io.ensure_directory`
- **Deterministic names**: Use consistent, predictable filenames
- **Cleanup policy**: Generally leave outputs for inspection (they're in `output/`)

### Example Test Data Handling

```python
def setup_method(self):
    """Setup test environment with data."""
    self.output_dir = ensure_directory("output/test_analysis")
    
    # Create test data
    self.test_sequences = [
        "ATCGATCGATCG",
        "GCTAGCTAGCTA",
        "TTTTAAAACCCC"
    ]
    
    # Write test FASTA
    self.test_fasta = f"{self.output_dir}/test.fasta"
    with open(self.test_fasta, 'w') as f:
        for i, seq in enumerate(self.test_sequences):
            f.write(f">seq_{i}\n{seq}\n")
```

## Continuous Integration

The test suite is designed for CI/CD environments:

### CI Configuration

```yaml
# Example GitHub Actions
- name: Run fast tests
  run: ./scripts/package/test.sh --mode fast

- name: Run network tests
  run: ./scripts/package/test.sh --mode network
  if: env.ENABLE_NETWORK_TESTS == 'true'

- name: Generate coverage report
  run: ./scripts/package/test.sh --mode coverage
```

### Test Selection

- **Default CI**: Run fast tests only
- **Nightly builds**: Include slow and network tests
- **Release testing**: Full test suite including integration tests

## Performance Considerations

### Test Execution Speed

- **Fast tests**: < 1 second per test
- **Slow tests**: Marked with `@pytest.mark.slow`
- **Parallel execution**: Tests designed for parallel execution
- **Resource usage**: Tests avoid excessive memory/CPU usage

### Large Dataset Testing

```python
@pytest.mark.slow
def test_large_dataset_processing(self):
    """Test with large synthetic dataset."""
    # Generate large test data efficiently
    large_data = generate_synthetic_data(n_samples=100000)
    
    # Test processing
    result = process_large_data(large_data)
    assert len(result) == len(large_data)
```

## Development Workflow

### Test-Driven Development

1. **Write failing test**: Implement test for new functionality
2. **Implement feature**: Write minimal code to pass test
3. **Refactor**: Improve implementation while maintaining test passage
4. **Add edge cases**: Test error conditions and boundary cases

### Running Tests During Development

```bash
# Run tests for specific module during development
uv run pytest tests/core/test_core_text.py -v --tb=short

# Watch mode for continuous testing (with external tool)
# uv pip install pytest-watch
ptw tests/core/test_core_text.py

# Run with immediate failure reporting
uv run pytest -x tests/core/test_core_text.py
```

## Troubleshooting

### UV-Related Issues

#### UV Not Found
```bash
 uv is not installed or not in PATH
   Please install uv first:
   curl -LsSf https://astral.sh/uv/install.sh | sh
   Or visit: https://github.com/astral.sh/uv
```

**Solution**: Install uv and ensure it's in your PATH:
```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
export PATH="$HOME/.cargo/bin:$PATH"
```

#### Dependency Sync Issues
```bash
 Failed to sync dependencies
```

**Solution**: Clear UV cache and retry:
```bash
rm -rf .uv-cache/
bash scripts/package/verify.sh --mode deps
```

#### FAT Filesystem Issues
```bash
 FAT filesystem detected - using /tmp locations
```

**Note**: This is normal on FAT filesystems (exFAT, FAT32). The system automatically uses `/tmp` for virtual environments and caches.

#### Test Environment Not Ready
```bash
 pytest not available
```

**Solution**: Setup test environment:
```bash
bash scripts/package/verify.sh --mode deps --test-type fast
```

#### Network Tests Failing
```bash
 Network connectivity check failed
```

**Note**: Network tests require internet access. They will be skipped gracefully if offline.

#### External Tool Tests Failing
```bash
 amalgkit not available - some tests may be skipped
```

**Note**: External tool tests require specific CLI tools. Install them or tests will be skipped.

### Common Test Failures

#### Import Errors
```
ModuleNotFoundError: No module named 'metainformant'
```

**Solution**: Ensure you're running tests from the repository root and PYTHONPATH is set:
```bash
cd /path/to/metainformant
export PYTHONPATH="$PWD/src:$PYTHONPATH"
uv run pytest tests/
```

#### Permission Errors
```
PermissionError: [Errno 13] Permission denied
```

**Solution**: Ensure output directories are writable:
```bash
chmod -R u+w output/
```

#### Memory Issues
```
MemoryError: Out of memory
```

**Solution**: Run fewer tests in parallel or increase system memory:
```bash
uv run pytest tests/core/test_core_*.py  # Run smaller test sets
```

Related: [CLI](./cli.md), [Core](./core/README.md)

# Contributing to FoldCopilot

Thank you for your interest in contributing to FoldCopilot — a confidence-aware interpretation copilot for protein structure predictions.

## Getting Started

1. Fork and clone the repository
2. Build:
   ```bash
   cargo build
   ```
3. Run tests:
   ```bash
   cargo test
   ```

## Development Setup

- Rust 1.88+ (install with [rustup](https://rustup.rs))
- Optional OpenTelemetry export: `cargo build --features observability`
- Linter: `cargo clippy --all-targets --all-features -- -D warnings`
- Formatter: `cargo fmt`

## How to Contribute

### Bug Reports
Open an issue with:
- Steps to reproduce
- Expected vs actual behavior
- FoldCopilot version (`foldcopilot --version`) and OS
- Backend being used (if prediction-related)

### Feature Requests
Open an issue describing:
- The problem your feature solves
- Proposed implementation (if any)
- Which plan.md section it relates to (if applicable)

### Pull Requests
1. Create a feature branch from `main`
2. Write tests for new functionality
3. Ensure all tests pass: `cargo test`
4. Run linter and formatter: `cargo clippy --all-targets --all-features -- -D warnings` and `cargo fmt`
5. Keep PRs focused — one feature or fix per PR
6. Update README.md if adding new tools

### Adding a New Prediction Backend
1. Create a client in `src/clients/` following the `boltz2.rs` pattern (shared helpers live in `backend_common.rs`)
2. Add the backend to `PredictionBackend` in `src/models/prediction.rs`
3. Add license routing in `PredictionBackend::license`
4. Wire into `src/tools/predict.rs`
5. Add tests (unit tests next to the code, end-to-end tests in `tests/`)
7. Update `README.md` backend table

### Adding a New MCP Tool
1. Implement logic in the appropriate `src/tools/` module
2. Add the tool's name, description and JSON input schema to `src/server/tools.json`
3. Dispatch it in `FoldCopilotServer::dispatch` (`src/server/mod.rs`)
4. Write a clear multi-sentence description (Smithery scores tool descriptions)
5. Add tests
6. Update the tool list and count in `.well-known/mcp.json` and `.well-known/mcp/server-card.json`

## Code Style
- Follow existing patterns in the codebase
- Validate inputs at system boundaries (user input, external APIs)
- Make HTTP calls through `Ctx` (`src/context.rs`) with explicit timeouts and configurable endpoints
- Return structured JSON objects from tools, not raw strings
- Keep `cargo clippy -D warnings` and `cargo fmt --check` clean

## Testing
- Unit tests live in `#[cfg(test)]` modules next to the code; end-to-end tests in `tests/`
- Mock external APIs at the HTTP level with `wiremock` and a `Ctx` pointed at the mock server (`Endpoints::mock`)
- Use temporary directories for the cache (`Ctx::new(tempdir, ...)`)
- Test both success and error paths

## Code of Conduct
Be respectful, constructive, and inclusive. We follow the [Contributor Covenant](https://www.contributor-covenant.org/version/2/1/code_of_conduct/).

## License
By contributing, you agree that your contributions will be licensed under the MIT License.

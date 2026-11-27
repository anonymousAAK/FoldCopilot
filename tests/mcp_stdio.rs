//! End-to-end: drive the `foldcopilot` binary over the stdio transport with raw JSON-RPC.

use std::io::{BufRead, BufReader, Write};
use std::process::{Child, ChildStdin, Command, Stdio};

use serde_json::{Value, json};

struct Session {
    child: Child,
    stdin: ChildStdin,
    stdout: BufReader<std::process::ChildStdout>,
    next_id: i64,
}

impl Session {
    fn start(home: &std::path::Path) -> Self {
        let mut child = Command::new(env!("CARGO_BIN_EXE_foldcopilot"))
            .env("HOME", home)
            .env("PATH", "/usr/bin:/bin")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::null())
            .spawn()
            .expect("spawn foldcopilot");
        let stdin = child.stdin.take().unwrap();
        let stdout = BufReader::new(child.stdout.take().unwrap());
        let mut s = Session { child, stdin, stdout, next_id: 1 };
        let init = s.request(
            "initialize",
            json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "1"}}),
        );
        assert_eq!(init["result"]["serverInfo"]["name"], "FoldCopilot");
        assert_eq!(init["result"]["serverInfo"]["version"], env!("CARGO_PKG_VERSION"));
        assert!(init["result"]["instructions"].as_str().unwrap().contains("pLDDT"));
        s.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
        s
    }

    fn send(&mut self, msg: Value) {
        writeln!(self.stdin, "{msg}").unwrap();
        self.stdin.flush().unwrap();
    }

    /// Send a request and return its response, collecting notifications seen meanwhile.
    fn request_with_notes(&mut self, method: &str, params: Value) -> (Value, Vec<Value>) {
        let id = self.next_id;
        self.next_id += 1;
        self.send(json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params}));
        let mut notes = Vec::new();
        loop {
            let mut line = String::new();
            assert!(self.stdout.read_line(&mut line).unwrap() > 0, "server closed stdout");
            let msg: Value = serde_json::from_str(&line).unwrap();
            if msg["id"] == json!(id) {
                return (msg, notes);
            }
            notes.push(msg);
        }
    }

    fn request(&mut self, method: &str, params: Value) -> Value {
        self.request_with_notes(method, params).0
    }

    fn call(&mut self, name: &str, args: Value) -> Value {
        self.request("tools/call", json!({"name": name, "arguments": args}))["result"].clone()
    }
}

impl Drop for Session {
    fn drop(&mut self) {
        let _ = self.child.kill();
    }
}

#[test]
fn stdio_session_end_to_end() {
    let home = tempfile::tempdir().unwrap();
    let mut s = Session::start(home.path());

    let tools = s.request("tools/list", json!({}));
    let tools = tools["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 34);
    let predict = tools.iter().find(|t| t["name"] == "predict_structure").unwrap();
    assert_eq!(predict["inputSchema"]["required"], json!(["sequences"]));
    assert_eq!(predict["inputSchema"]["properties"]["backend"]["default"], "boltz2");

    // Pure tool: structured content plus a JSON text block.
    let r = s.call("explain_score", json!({"score": 73.5}));
    assert_eq!(r["isError"], false);
    assert_eq!(r["structuredContent"]["bucket"], "high");
    let text: Value = serde_json::from_str(r["content"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(text, r["structuredContent"]);

    // Rejected input is an {"error": ...} result, not a protocol error.
    let r = s.call("lookup_structure", json!({"uniprot_id": "P0@"}));
    assert!(r["structuredContent"]["error"].as_str().unwrap().contains("Invalid UniProt ID"));

    // Missing required argument -> tool error.
    let r = s.call("explain_pae_score", json!({}));
    assert_eq!(r["isError"], true);

    // Design validation over the wire.
    let pdb: String = (1..=30)
        .map(|i| format!("ATOM  {i:5}  CA  ALA A{i:4}       0.000   0.000   0.000  1.00 92.00           C\n"))
        .collect();
    let r = s.call("validate_design", json!({"pdb_content": pdb, "design_tool": "bindcraft"}));
    assert_eq!(r["structuredContent"]["verdict"], "high_quality");

    // Prediction with no backend installed fails cleanly and reports progress.
    let (resp, notes) = s.request_with_notes(
        "tools/call",
        json!({"name": "predict_structure", "arguments": {"sequences": ["MKTVRQERLKSIVRILERSK"]}, "_meta": {"progressToken": "p1"}}),
    );
    let r = &resp["result"]["structuredContent"];
    assert_eq!(r["status"], "failed");
    assert!(r["error_message"].as_str().unwrap().contains("Boltz-2 CLI not found"));
    let progress: Vec<f64> = notes
        .iter()
        .filter(|n| n["method"] == "notifications/progress")
        .map(|n| n["params"]["progress"].as_f64().unwrap())
        .collect();
    assert_eq!(progress, vec![0.0, 1.0, 2.0, 3.0, 4.0]);

    let h = s.call("health", json!({}));
    assert_eq!(h["structuredContent"]["status"], "healthy");
    assert_eq!(h["structuredContent"]["tools_count"], 34);
    assert_eq!(h["structuredContent"]["backends_installed"], 0);
}

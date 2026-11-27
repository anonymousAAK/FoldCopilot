//! Golden test: tool outputs must equal the outputs the original implementation produced
//! for the same upstream data (`tests/fixtures/*_expected.json`).

use foldcopilot::context::{Ctx, Endpoints};
use foldcopilot::server::FoldCopilotServer;
use serde_json::{Value, json};
use wiremock::matchers::{method, path, query_param};
use wiremock::{Mock, MockServer, ResponseTemplate};

async fn serve_fixture_routes(server: &MockServer) {
    let routes: Value = serde_json::from_str(include_str!("fixtures/afdb_p04637_routes.json")).unwrap();
    for (route, spec) in routes.as_object().unwrap() {
        let body = spec["body"].as_str().unwrap().replace("{BASE}", &server.uri());
        let ct = spec["content_type"].as_str().unwrap();
        let (p, q) = route.split_once('?').unwrap_or((route, ""));
        let mut m = Mock::given(method("GET")).and(path(p));
        for kv in q.split('&').filter(|s| !s.is_empty()) {
            let (k, v) = kv.split_once('=').unwrap();
            m = m.and(query_param(k, v));
        }
        m.respond_with(ResponseTemplate::new(200).set_body_raw(body, ct)).mount(server).await;
    }
}

#[tokio::test]
async fn assess_confidence_matches_original_output() {
    let mock = MockServer::start().await;
    serve_fixture_routes(&mock).await;
    let tmp = tempfile::tempdir().unwrap();
    let server = FoldCopilotServer::new(Ctx::new(tmp.path().to_path_buf(), Endpoints::mock(&mock.uri())));
    let expected: Value = serde_json::from_str(include_str!("fixtures/afdb_p04637_expected.json")).unwrap();

    let args = json!({"uniprot_id": "p04637"}).as_object().unwrap().clone();
    let report = server.call("assess_confidence", args.clone(), None).await.unwrap();
    assert_eq!(report, expected["assess_confidence"]);
    assert_eq!(
        serde_json::to_string(&report).unwrap(),
        serde_json::to_string(&expected["assess_confidence"]).unwrap(),
        "key order differs"
    );

    let explained = server
        .call("explain_report", json!({"confidence_report": report}).as_object().unwrap().clone(), None)
        .await
        .unwrap();
    assert_eq!(explained, expected["explain_report"]);

    // Second call is served from the on-disk cache, with the network gone.
    drop(mock);
    let cached = server.call("assess_confidence", args, None).await.unwrap();
    assert_eq!(cached, expected["assess_confidence"]);
}

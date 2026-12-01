package main

import (
	"encoding/json"
	"strings"
	"testing"
)

func TestStage4InputChecksSessionAndNativeModels(t *testing.T) {
	model := Sequence{ID: "model1", Protein: "MA", Group: "gene", Label: "Example model",
		Metadata: json.RawMessage(`{"region_id":"locus1","start":10}`)}
	app := App{data: Dataset{ReviewID: "editor", SourceReviewID: "source"}, byID: map[string]Sequence{"model1": model}}
	analyses := map[string]any{"gene": map[string]any{"alignment": Result{ID: "missing"}, "tree": Result{ID: "missing"}}}
	payload := func(source string, member Sequence) stage4Envelope {
		raw, err := json.Marshal(map[string]any{"source_review_id": source, "alignment_review_id": "editor",
			"members": []Sequence{member}, "analyses": analyses})
		if err != nil {
			t.Fatal(err)
		}
		return stage4Envelope{SHA: digest(raw), Payload: string(raw)}
	}
	if err := app.checkStage4Input(payload("other", model)); err == nil || !strings.Contains(err.Error(), "different review session") {
		t.Fatalf("Different session: %v", err)
	}
	changed := model
	changed.Metadata = json.RawMessage(`{"region_id":"locus1","start":20}`)
	if err := app.checkStage4Input(payload("source", changed)); err == nil || !strings.Contains(err.Error(), "Model differs") {
		t.Fatalf("Changed locus metadata: %v", err)
	}
	if err := app.checkStage4Input(payload("source", model)); err == nil || !strings.Contains(err.Error(), "Invalid saved result ID") {
		t.Fatalf("Missing checkpoint: %v", err)
	}
}

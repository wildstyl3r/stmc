package gui

import (
	"reflect"
	"testing"
)

type flagsTestStruct struct {
	Active    bool `form:"label=~ Active flag"`
	Inactive  bool
	Hidden    bool `form:"hide"`
	NotBool   int
	unexporte bool
}

func TestCollectBoolFlags(t *testing.T) {
	v := reflect.ValueOf(&flagsTestStruct{Active: true}).Elem()
	flags := collectBoolFlags(v)
	if len(flags) != 2 {
		t.Fatalf("expected 2 bool flags, got %d: %+v", len(flags), flags)
	}
	if flags[0].name != "Active flag" || flags[0].index != 0 || !v.Field(flags[0].index).Bool() {
		t.Errorf("unexpected first flag: %+v", flags[0])
	}
	if flags[1].name != "Inactive" || flags[1].index != 1 {
		t.Errorf("unexpected second flag: %+v", flags[1])
	}
}

func TestGetZeroFieldsSkipsBools(t *testing.T) {
	v := reflect.ValueOf(&flagsTestStruct{}).Elem()
	zero := getZeroFields(v.Type(), v)
	for _, boolName := range []string{"Active flag", "Inactive", "Hidden"} {
		if _, ok := zero[boolName]; ok {
			t.Errorf("bool field %s should not be listed as zero field", boolName)
		}
	}
	if _, ok := zero["NotBool"]; !ok {
		t.Errorf("NotBool should be listed as zero field")
	}
}

func TestParseFormTagOptions(t *testing.T) {
	meta := parseFormTag("label=Emission type,options=Cosine|ForwardIsotropic|Forward")
	if len(meta.Options) != 3 || meta.Options[0] != "Cosine" || meta.Options[2] != "Forward" {
		t.Fatalf("unexpected options: %+v", meta.Options)
	}
}

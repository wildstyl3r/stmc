package config

import (
	"fmt"
	"math"
	"os"
	"path/filepath"
	"strings"
	"testing"

	"github.com/wildstyl3r/stmc/internal/messages"
)

type captureLogger struct {
	infos    []string
	failures []string
}

func (l *captureLogger) Info(format string, args ...any) {
	l.infos = append(l.infos, fmt.Sprintf(format, args...))
}

func (l *captureLogger) Failure(format string, args ...any) {
	l.failures = append(l.failures, fmt.Sprintf(format, args...))
}

func (l *captureLogger) Progress(string, float64) (func(string), func(float64), func()) {
	return func(string) {}, func(float64) {}, func() {}
}

func (l *captureLogger) Busy(string) func() { return func() {} }

var _ messages.Logger = (*captureLogger)(nil)

func writeTempConfig(t *testing.T, content string) Flags {
	t.Helper()
	path := filepath.Join(t.TempDir(), "test_config.toml")
	if err := os.WriteFile(path, []byte(content), 0600); err != nil {
		t.Fatal(err)
	}
	return Flags{
		ConfigFileNamePointer: &path,
		Verbose:               boolPtr(true),
		Threads:               intPtr(1),
	}
}

func boolPtr(b bool) *bool { return &b }
func intPtr(i int) *int    { return &i }

const validConfig = `
OutputDir = "%s"
InputUnits = { P = "Torr", L = "cm" }
Species = { "He" = 1 }
[Models.m1]
GapLength = 1.5
CathodeFallPotential = 150.0
CathodeFallLength = 1.3
Pressure = 1
ElasticScatteringMode = "Isotropic"
InelasticScatteringMode = "Isotropic"
`

func TestLoadConfigValid(t *testing.T) {
	content := fmt.Sprintf(validConfig, filepath.Join(t.TempDir(), "out"))
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	if len(logger.failures) > 0 {
		t.Fatalf("unexpected failures: %v", logger.failures)
	}
	if len(c.Models) != 1 {
		t.Fatalf("expected 1 model, got %d", len(c.Models))
	}
	if len(meta.Undecoded()) != 0 {
		t.Fatalf("unexpected undecoded fields: %v", meta.Undecoded())
	}
}

func TestLoadConfigUnknownFieldReported(t *testing.T) {
	content := fmt.Sprintf(validConfig, t.TempDir()) + "\nDensityNorm = false\n"
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	LoadConfig(flags, logger)
	found := false
	for _, f := range logger.failures {
		if strings.Contains(f, "DensityNorm") {
			found = true
		}
	}
	if !found {
		t.Fatalf("failure message should name the unknown field, got: %v", logger.failures)
	}
}

func TestCheckAndUnifyRejectsUnknownMode(t *testing.T) {
	content := fmt.Sprintf(validConfig, t.TempDir()) + "CalculationMode = \"Bogus\"\n"
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	mp := c.Models["m1"]
	if mp.CheckAndUnify("m1", &c, &meta, logger) {
		t.Fatal("CheckAndUnify should reject unknown calculation mode")
	}
	found := false
	for _, info := range logger.infos {
		if strings.Contains(info, "Wrong calculation mode") {
			found = true
		}
	}
	if !found {
		t.Fatalf("status should report wrong calculation mode, got: %v", logger.infos)
	}
}

func TestCheckAndUnifyRejectsPressureConflict(t *testing.T) {
	content := fmt.Sprintf(validConfig, t.TempDir()) + "PressureGapLength = 1.5\n"
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	mp := c.Models["m1"]
	if mp.CheckAndUnify("m1", &c, &meta, logger) {
		t.Fatal("CheckAndUnify should reject simultaneous Pressure and PressureGapLength")
	}
}

func TestCheckAndUnifyAcceptsPressureAlternative(t *testing.T) {
	content := fmt.Sprintf(validConfig, t.TempDir()) + "PressureGapLength = 1.5\n"
	content = strings.Replace(content, "Pressure = 1\n", "", 1)
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	mp := c.Models["m1"]
	if !mp.CheckAndUnify("m1", &c, &meta, logger) {
		t.Fatalf("CheckAndUnify should accept PressureGapLength alternative, got: %v", logger.infos)
	}
	const torr = 101325. / 760.
	if math.Abs(mp.Pressure-torr) > 1e-6 {
		t.Errorf("Pressure should be derived from pL/L (1 Torr), got %v", mp.Pressure)
	}
}

func TestCheckAndUnifyAcceptsZeroSheathBasic(t *testing.T) {
	content := strings.Replace(fmt.Sprintf(validConfig, t.TempDir()), "CathodeFallLength = 1.3", "CathodeFallLength = 0", 1)
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	mp := c.Models["m1"]
	if !mp.CheckAndUnify("m1", &c, &meta, logger) {
		t.Fatalf("CheckAndUnify should accept zero sheath length for Basic mode, got: %v", logger.infos)
	}
}

func TestCheckAndUnifyRejectsZeroSheathForSheathOptimizationModes(t *testing.T) {
	for _, mode := range []string{"Current", "Voltage", "Gamma"} {
		t.Run(mode, func(t *testing.T) {
			content := strings.Replace(fmt.Sprintf(validConfig, t.TempDir()), "CathodeFallLength = 1.3", "CathodeFallLength = 0", 1)
			content += fmt.Sprintf("CalculationMode = %q\n", mode)
			flags := writeTempConfig(t, content)
			logger := &captureLogger{}
			c, meta := LoadConfig(flags, logger)
			mp := c.Models["m1"]
			if mp.CheckAndUnify("m1", &c, &meta, logger) {
				t.Fatalf("CheckAndUnify should reject zero sheath length for %s mode", mode)
			}
			found := false
			for _, info := range logger.infos {
				if strings.Contains(info, "CathodeFallLength must be positive") {
					found = true
					break
				}
			}
			if !found {
				t.Fatalf("status should report the CathodeFallLength requirement, got: %v", logger.infos)
			}
		})
	}
}

func TestCheckAndUnifyKeepsTomlTaggedEmissionEnergy(t *testing.T) {
	content := strings.Replace(fmt.Sprintf(validConfig, t.TempDir()), "CathodeFallLength = 1.3", "CathodeFallLength = 1.3\nMinEmittableEnergy = 750.0\nMaxEmittableEnergy = 750.0", 1)
	flags := writeTempConfig(t, content)
	logger := &captureLogger{}
	c, meta := LoadConfig(flags, logger)
	mp := c.Models["m1"]
	if !mp.CheckAndUnify("m1", &c, &meta, logger) {
		t.Fatalf("CheckAndUnify failed: %v", logger.infos)
	}
	if mp.MinimalEmissionEnergy != 750.0 || mp.MaximalEmissionEnergy != 750.0 {
		t.Fatalf("TOML-tagged emission energies were overwritten: got %v/%v", mp.MinimalEmissionEnergy, mp.MaximalEmissionEnergy)
	}
}

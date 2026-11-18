package model

import (
	"math"
	"testing"

	"github.com/wildstyl3r/stmc/internal/config"
)

// func TestGetTimeMotionConstants(t *testing.T) {
// 	m := Model{
// 		Parameters: config.ModelParameters{
// 			CathodeFallLength:    0.001,
// 			CathodeFallPotential: 1000,
// 			ConstEField:          -100,
// 		},
// 		inverseCathodeFallLength: 1000,
// 	}
// 	tests := []struct{ x, e float64 }{
// 		{0, 0},
// 		{0.0002, 15},
// 		{0.00032, 5},
// 		{0.000032, 245},
// 	}
// 	for i := range tests {
// 		particle := Particle{
// 			x:        tests[i].x,
// 			eKinetic: tests[i].e,
// 		}
// 		particle.recalcParams(&m)
// 		checkX, _ := particle.trajectory.PositionAfterTime(particle.x, 0, &m, true)
// 		if math.Abs(checkX-tests[i].x) > 1e-9 {
// 			t.Errorf("want x0 = %f, got %f", tests[i].x, checkX)
// 			return
// 		}
// 		checkX, _ = particle.trajectory.PositionAfterTime(particle.x, particle.trajectory.TimeBetweenPositionsNoReversal(particle.x, 4*particle.x, &m, true), &m, true)
// 		if math.Abs(checkX-particle.x*4) > 1e-9 {
// 			t.Errorf("want x0 = %f, got %f", particle.x*4, checkX)
// 			return
// 		}
// 	}

// }

func TestInitVarsZeroSheath(t *testing.T) {
	m := Model{
		Parameters: config.ModelParameters{
			GapLength:            0.01,
			CathodeFallLength:    0,
			CathodeFallPotential: 300,
			ConstEField:          -100,
			GasDensity:           1e22,
		},
	}
	m.InitVars()

	if m.Vs != 0 {
		t.Errorf("want Vs = 0 for zero sheath, got %v", m.Vs)
	}
	if m.inverseCathodeFallLength != 0 {
		t.Errorf("want inverseCathodeFallLength = 0, got %v", m.inverseCathodeFallLength)
	}
	if m.inverseCathodePotential != 0 {
		t.Errorf("want inverseCathodePotential = 0, got %v", m.inverseCathodePotential)
	}
	if m.FieldSwitchPosition != 0 {
		t.Errorf("want FieldSwitchPosition = 0, got %v", m.FieldSwitchPosition)
	}
	for name, value := range map[string]float64{
		"EFieldScale":             m.EFieldScale,
		"sheathTimeOuterConstant": m.sheathTimeOuterConstant,
		"sheathTimeInnerConstant": m.sheathTimeInnerConstant,
	} {
		if math.IsInf(value, 0) || math.IsNaN(value) {
			t.Errorf("want finite %s, got %v", name, value)
		}
	}

	wantSwitch := m.Parameters.ConstEField * m.Parameters.SimulationLength()
	if m.FieldSwitchPotential != wantSwitch {
		t.Errorf("want FieldSwitchPotential = %v, got %v", wantSwitch, m.FieldSwitchPotential)
	}
	if m.SheathPotentialCorrection != wantSwitch {
		t.Errorf("want SheathPotentialCorrection = %v, got %v", wantSwitch, m.SheathPotentialCorrection)
	}
	if got := m.VfromL(0); math.Abs(got-wantSwitch) > 1e-12 {
		t.Errorf("want VfromL(0) = %v, got %v", wantSwitch, got)
	}
	if got := m.EFieldFromL(0.5 * m.Parameters.SimulationLength()); got != m.Parameters.ConstEField {
		t.Errorf("want uniform field %v, got %v", m.Parameters.ConstEField, got)
	}
	if got := m.EFieldFromPotential(wantSwitch); got != m.Parameters.ConstEField {
		t.Errorf("want uniform field %v at the cathode, got %v", m.Parameters.ConstEField, got)
	}

	reducedAtCathode := m.ReducedFieldAtCathode()
	reducedMidSheath := m.ReducedFieldMidSheath()
	for name, value := range map[string]float64{
		"ReducedFieldAtCathode": reducedAtCathode,
		"ReducedFieldMidSheath": reducedMidSheath,
	} {
		if math.IsInf(value, 0) || math.IsNaN(value) || value <= 0 {
			t.Errorf("want finite positive %s, got %v", name, value)
		}
	}
	if reducedAtCathode != reducedMidSheath {
		t.Errorf("want equal reduced fields for a uniform field, got %v and %v", reducedAtCathode, reducedMidSheath)
	}
}

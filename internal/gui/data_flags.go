package gui

import (
	"maps"
	"slices"

	"fyne.io/fyne/v2"
	"fyne.io/fyne/v2/container"
	"fyne.io/fyne/v2/layout"
	"fyne.io/fyne/v2/widget"
	"github.com/wildstyl3r/stmc/internal/output"
)

func CheckboxizeDataFlags(df *output.DataFlags) fyne.CanvasObject {
	checkBoxes := []fyne.CanvasObject{}
	for _, name := range slices.Sorted(maps.Keys(df.Sequentials)) {
		checkBoxes = append(checkBoxes, newSaveFlagCheck(name, df.Sequentials[name].SaveFlag))
	}
	for _, name := range slices.Sorted(maps.Keys(df.Custom)) {
		checkBoxes = append(checkBoxes, newSaveFlagCheck(name, df.Custom[name].SaveFlag))
	}
	return container.New(layout.NewRowWrapLayout(), checkBoxes...)
}

func newSaveFlagCheck(name string, flag *bool) *widget.Check {
	check := widget.NewCheck(name, func(b bool) {
		*flag = b
	})
	check.SetChecked(*flag)
	return check
}

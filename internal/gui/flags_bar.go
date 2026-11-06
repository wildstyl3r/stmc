package gui

import (
	"reflect"
	"strings"

	"fyne.io/fyne/v2"
	"fyne.io/fyne/v2/canvas"
	"fyne.io/fyne/v2/container"
	"fyne.io/fyne/v2/layout"
	"fyne.io/fyne/v2/theme"
	"fyne.io/fyne/v2/widget"
)

type boolFlag struct {
	index int
	name  string
}

func collectBoolFlags(val reflect.Value) []boolFlag {
	typ := val.Type()
	flags := make([]boolFlag, 0, typ.NumField())
	for i := 0; i < typ.NumField(); i++ {
		sf := typ.Field(i)
		if !sf.IsExported() || sf.Type.Kind() != reflect.Bool {
			continue
		}
		meta := parseFormTag(sf.Tag.Get("form"))
		if meta.Hidden {
			continue
		}
		name := meta.Label
		if name == "" {
			name = sf.Name
		}
		flags = append(flags, boolFlag{index: i, name: strings.TrimSpace(strings.TrimPrefix(name, "~"))})
	}
	return flags
}

func buildFlagsBar(val reflect.Value) fyne.CanvasObject {
	flags := collectBoolFlags(val)
	if len(flags) == 0 {
		return nil
	}

	badges := container.New(layout.NewRowWrapLayout())
	selector := widget.NewSelect(nil, nil)
	var refresh func()
	addBtn := widget.NewButton("Add flag", func() {
		selected := selector.Selected
		if selected == "" {
			return
		}
		for _, f := range flags {
			if f.name == selected && !val.Field(f.index).Bool() {
				val.Field(f.index).SetBool(true)
				break
			}
		}
		refresh()
	})
	refresh = func() {
		active := make([]fyne.CanvasObject, 0, len(flags))
		inactive := make([]string, 0, len(flags))
		for _, f := range flags {
			if val.Field(f.index).Bool() {
				flag := f
				active = append(active, makeBadge(flag.name, func() {
					val.Field(flag.index).SetBool(false)
					refresh()
				}))
			} else {
				inactive = append(inactive, f.name)
			}
		}
		badges.Objects = active
		badges.Refresh()

		selector.SetOptions(inactive)
		selector.Selected = ""
		selector.Refresh()
		if len(inactive) == 0 {
			selector.Hide()
			addBtn.Hide()
		} else {
			selector.Show()
			addBtn.Show()
		}
	}
	refresh()

	return container.NewVBox(badges, container.NewHBox(selector, addBtn))
}

func makeBadge(text string, onClose func()) fyne.CanvasObject {
	background := canvas.NewRectangle(theme.Color(theme.ColorNameInputBackground))
	content := container.NewHBox(
		widget.NewLabel(text),
		widget.NewButtonWithIcon("", theme.CancelIcon(), onClose),
	)
	return container.NewStack(background, container.NewPadded(content))
}

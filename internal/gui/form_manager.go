package gui

import (
	"fmt"
	"io"
	"os"
	"reflect"
	"runtime/debug"

	"fyne.io/fyne/v2"
	"fyne.io/fyne/v2/container"
	"fyne.io/fyne/v2/dialog"
	"fyne.io/fyne/v2/storage"
	"fyne.io/fyne/v2/widget"
	"github.com/BurntSushi/toml"
	"github.com/wildstyl3r/stmc/internal/config"
	"github.com/wildstyl3r/stmc/internal/messages"
	"github.com/wildstyl3r/stmc/internal/output"
	"github.com/wildstyl3r/stmc/internal/router"
)

const tomlExt = ".toml"

type FormManager struct {
	data           any
	configFilename *widget.Label
	window         fyne.Window
	form           *widget.Form
	confFlags      *config.Flags
	dataFlags      *output.DataFlags
	logger         messages.Logger
}

func (fm *FormManager) Refresh() {
	fm.form.Items = nil
	rv := reflect.ValueOf(fm.data).Elem()
	buildNestedForm(fm.form, rv, fm.window, FieldMeta{})
	fm.form.Refresh()
}

func (fm *FormManager) GetContent() fyne.CanvasObject {
	configFile := container.NewBorder(
		nil, nil, container.NewHBox(fm.loadButton(), fm.saveButton()),
		fm.runButton(), container.NewScroll(fm.configFilename),
	)
	return container.NewVBox(configFile, fm.form)
}

func (fm *FormManager) loadButton() fyne.CanvasObject {
	return widget.NewButton("Load", func() {
		dialog.ShowFileOpen(func(r fyne.URIReadCloser, err error) {
			if err != nil || r == nil {
				return
			}
			defer r.Close()

			data, err := io.ReadAll(r)
			if err != nil {
				dialog.ShowError(err, fm.window)
				return
			}
			fresh := reflect.New(reflect.TypeOf(fm.data).Elem()).Interface()
			if err := toml.Unmarshal(data, fresh); err != nil {
				dialog.ShowError(fmt.Errorf("invalid config file: %v", err), fm.window)
				return
			}
			fm.data = fresh
			fm.configFilename.SetText(r.URI().Path())
			fm.confFlags.ConfigFileNamePointer = &fm.configFilename.Text
			fm.Refresh()
		}, fm.window)
	})
}

func (fm *FormManager) writeConfigTo(writer fyne.URIWriteCloser) {
	defer writer.Close()
	data, err := toml.Marshal(fm.data)
	if err != nil {
		dialog.ShowError(fmt.Errorf("failed to encode config: %v", err), fm.window)
		return
	}
	if _, err := writer.Write(data); err != nil {
		dialog.ShowError(fmt.Errorf("failed to write config: %v", err), fm.window)
		return
	}
	fm.configFilename.SetText(writer.URI().Path())
	fm.confFlags.ConfigFileNamePointer = &fm.configFilename.Text
}

func (fm *FormManager) writeConfig(path string) error {
	f, err := os.Create(path)
	if err != nil {
		return err
	}
	if err := toml.NewEncoder(f).Encode(fm.data); err != nil {
		f.Close()
		return fmt.Errorf("failed to encode config: %v", err)
	}
	if err := f.Close(); err != nil {
		return err
	}
	fm.configFilename.SetText(path)
	fm.confFlags.ConfigFileNamePointer = &fm.configFilename.Text
	return nil
}

func (fm *FormManager) saveAsDialog(afterSave func()) {
	saveDialog := dialog.NewFileSave(func(writer fyne.URIWriteCloser, err error) {
		if err != nil || writer == nil {
			return
		}
		uri := writer.URI()
		if uri.Extension() != tomlExt {
			writer.Close()
			storage.Delete(uri)

			newName := uri.Name() + tomlExt
			parent, _ := storage.Parent(uri)
			newURI, _ := storage.Child(parent, newName)

			exists, _ := storage.Exists(newURI)
			if exists {
				dialog.ShowConfirm("Overwrite?",
					"A file named "+newName+" already exists. Overwrite?",
					func(confirm bool) {
						if !confirm {
							return
						}
						newWriter, err := storage.Writer(newURI)
						if err != nil {
							dialog.ShowError(err, fm.window)
							return
						}
						fm.writeConfigTo(newWriter)
						if afterSave != nil {
							afterSave()
						}
					}, fm.window)
				return
			}
			writer, err = storage.Writer(newURI)
			if err != nil {
				dialog.ShowError(err, fm.window)
				return
			}
		}
		fm.writeConfigTo(writer)
		if afterSave != nil {
			afterSave()
		}
	}, fm.window)
	saveDialog.SetFilter(storage.NewExtensionFileFilter([]string{tomlExt}))
	saveDialog.Show()
}

func (fm *FormManager) saveButton() fyne.CanvasObject {
	return widget.NewButton("Save as", func() {
		fm.saveAsDialog(nil)
	})
}

func (fm *FormManager) runButton() fyne.CanvasObject {
	return widget.NewButton("Save and run", func() {
		if fm.configFilename.Text == "" {
			fm.saveAsDialog(fm.runAsync)
			return
		}
		if err := fm.writeConfig(fm.configFilename.Text); err != nil {
			dialog.ShowError(fmt.Errorf("failed to save config: %v", err), fm.window)
			return
		}
		fm.runAsync()
	})
}

func (fm *FormManager) runAsync() {
	go func() {
		defer func() {
			if r := recover(); r != nil {
				stackTrace := string(debug.Stack())
				fyne.Do(func() {
					dialog.ShowError(fmt.Errorf("%v", r), fm.window)
				})
				fmt.Fprintf(os.Stderr, "CRITICAL ERROR: %v\n%s", r, stackTrace)
			}
		}()
		router.RunConsole(fm.confFlags, fm.dataFlags, fm.logger)
	}()
}

func NewFormManager(data any, filename string, w fyne.Window, cf *config.Flags, df *output.DataFlags, a fyne.App) *FormManager {
	fm := &FormManager{
		data:           data,
		configFilename: widget.NewLabel(filename),
		window:         w,
		form:           widget.NewForm(),
		confFlags:      cf,
		dataFlags:      df,
		logger:         messages.NewGUILogger(w, a),
	}
	fm.Refresh()
	return fm
}

package gui

import (
	"bufio"
	"fmt"
	"os"

	"fyne.io/fyne/v2"
	"fyne.io/fyne/v2/container"
	"fyne.io/fyne/v2/widget"
)

type widgetWriter struct {
	widget     *widget.TextGrid
	origStdout *os.File
}

func (w *widgetWriter) Write(p string) (n int, err error) {
	w.widget.Append(p + "\n")
	fmt.Fprintln(w.origStdout, p)
	return len(p), nil
}

func ShowConsoleWindow(a fyne.App) {
	consoleWindow := a.NewWindow("Console Output")
	consoleWindow.Resize(fyne.NewSize(600, 400))

	consoleOutput := widget.NewTextGrid()
	scrollContainer := container.NewScroll(consoleOutput)

	consoleWindow.SetContent(container.NewBorder(nil, widget.NewButton("Copy", func() {
		a.Clipboard().SetContent(consoleOutput.Text())
	}), nil, nil, scrollContainer))

	writer := &widgetWriter{widget: consoleOutput, origStdout: os.Stdout}

	r, w, err := os.Pipe()
	if err != nil {
		fyne.LogError("unable to create console output pipe", err)
		consoleWindow.Show()
		return
	}

	os.Stdout = w
	os.Stderr = w

	consoleWindow.Show()
	go func() {
		sc := bufio.NewScanner(r)
		for sc.Scan() {
			text := sc.Text()
			fyne.DoAndWait(func() {
				writer.Write(text)
			})
		}
		if err := sc.Err(); err != nil {
			fyne.LogError("console output reader stopped", err)
		}
	}()
}

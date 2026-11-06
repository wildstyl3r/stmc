//go:build windows

package console

import (
	"os"

	"golang.org/x/sys/windows"
)

var attachConsole = windows.NewLazySystemDLL("kernel32.dll").NewProc("AttachConsole")

const attachParentProcess = ^uintptr(0)

func Ensure() {
	if consoleAvailable() {
		return
	}
	r1, _, _ := attachConsole.Call(attachParentProcess)
	if r1 == 0 {
		return
	}
	out, err := os.OpenFile("CONOUT$", os.O_RDWR, 0)
	if err != nil {
		return
	}
	if in, err := os.OpenFile("CONIN$", os.O_RDONLY, 0); err == nil {
		os.Stdin = in
		windows.SetStdHandle(windows.STD_INPUT_HANDLE, windows.Handle(in.Fd()))
	}
	os.Stdout = out
	os.Stderr = out
	windows.SetStdHandle(windows.STD_OUTPUT_HANDLE, windows.Handle(out.Fd()))
	windows.SetStdHandle(windows.STD_ERROR_HANDLE, windows.Handle(out.Fd()))
}

func consoleAvailable() bool {
	h, err := windows.GetStdHandle(windows.STD_OUTPUT_HANDLE)
	if err != nil {
		return false
	}
	return h != 0 && h != windows.InvalidHandle
}

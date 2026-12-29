#ifndef MD_MATEDIT_H
#define MD_MATEDIT_H
#include <windows.h>
#include <stddef.h>

#define MATEDIT_CLASS L"ShinkouMatEdit"

#define MATEN_CHANGE 1
#define MATEN_SUBMIT 2

int  matedit_register(HINSTANCE inst);
void matedit_set_title(HWND win, const char *title);
void matedit_set_text(HWND win, const char *matrix_str);
int  matedit_get_text(HWND win, char *out, size_t cap);
void matedit_set_dims(HWND win, int rows, int cols);
void matedit_get_dims(HWND win, int *rows, int *cols);
void matedit_set_identity(HWND win);
void matedit_zero(HWND win);
void matedit_transpose(HWND win);
void matedit_set_dpi(HWND win, int dpi);
void matedit_refresh_theme(HWND win);

#endif

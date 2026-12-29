/* Optional Direct2D 1.0 path. No direct import of d2d1.dll or DXGI.
   Only hardware targets are requested. CPU/GDI fallback is in the caller. */
#include "gpu.h"
#include <d2d1.h>
#include <string.h>

typedef HRESULT (WINAPI *MakeFactory)(D2D1_FACTORY_TYPE, REFIID,
                                      const D2D1_FACTORY_OPTIONS *, void **);
static HMODULE module;
static ID2D1Factory *factory;
static ID2D1DCRenderTarget *target;
static ID2D1SolidColorBrush *brush;
static COLORREF current;
static int active, unavailable;

static D2D1_COLOR_F rgba(COLORREF c)
{
    D2D1_COLOR_F result = { GetRValue(c)/255.f, GetGValue(c)/255.f,
                            GetBValue(c)/255.f, 1.f };
    return result;
}

static void release_target(void)
{
    if (brush) ID2D1SolidColorBrush_Release(brush);
    if (target) ID2D1DCRenderTarget_Release(target);
    brush = NULL;
    target = NULL;
}

void gpu_close(void)
{
    if (active) gpu_end();
    release_target();
    if (factory) ID2D1Factory_Release(factory);
    factory = NULL;
    if (module) FreeLibrary(module);
    module = NULL;
    unavailable = 0;
}

static int init_factory(void)
{
    static const IID factory_id = {
        0x06152247, 0x6f50, 0x465a, {0x92,0x45,0x11,0x8b,0xfd,0x3b,0x60,0x07}
    };
    static const WCHAR suffix[] = L"\\d2d1.dll";
    WCHAR path[MAX_PATH];
    union { FARPROC raw; MakeFactory create; } fn;
    UINT len = GetSystemDirectoryW(path, MAX_PATH);
    if (!len || len > MAX_PATH - sizeof suffix / sizeof *suffix) return 0;
    memcpy(path+len, suffix, sizeof suffix);
    module = LoadLibraryW(path);
    if (!module) return 0;
    fn.raw = GetProcAddress(module, "D2D1CreateFactory");
    return fn.raw && SUCCEEDED(fn.create(D2D1_FACTORY_TYPE_SINGLE_THREADED,
                                         &factory_id, NULL, (void **)&factory));
}

static int make_target(void)
{
    /* One device-independent pixel maps exactly to one bitmap pixel. */
    D2D1_RENDER_TARGET_PROPERTIES props = {
        D2D1_RENDER_TARGET_TYPE_HARDWARE,
        {DXGI_FORMAT_B8G8R8A8_UNORM, D2D1_ALPHA_MODE_IGNORE},
        96.f, 96.f, D2D1_RENDER_TARGET_USAGE_NONE, D2D1_FEATURE_LEVEL_DEFAULT
    };
    return SUCCEEDED(ID2D1Factory_CreateDCRenderTarget(factory, &props, &target));
}

int gpu_begin(HDC dc, int width, int height, COLORREF background)
{
    RECT rect = {0,0,width,height};
    D2D1_COLOR_F bg = rgba(background);
    if (active || unavailable || !dc || width <= 0 || height <= 0) return 0;
    if ((!factory && !init_factory()) || (!target && !make_target())) {
        gpu_close();
        unavailable = 1;
        return 0;
    }
    if (FAILED(ID2D1DCRenderTarget_BindDC(target, dc, &rect))) {
        release_target();
        return 0;
    }
    if (!brush) {
        if (FAILED(ID2D1DCRenderTarget_CreateSolidColorBrush(target, &bg, NULL, &brush))) {
            release_target();
            return 0;
        }
        current = background;
    }
    ID2D1DCRenderTarget_BeginDraw(target);
    ID2D1DCRenderTarget_Clear(target, &bg);
    active = 1;
    return 1;
}

void gpu_line(float x0, float y0, float x1, float y1, COLORREF color, float width)
{
    D2D1_POINT_2F a = { x0, y0 }, b = { x1, y1 };
    if (!active || !(width > 0)) return;
    if (color != current) {
        D2D1_COLOR_F c = rgba(color);
        ID2D1SolidColorBrush_SetColor(brush, &c);
        current = color;
    }
    ID2D1DCRenderTarget_DrawLine(target, a, b, (ID2D1Brush *)brush, width, NULL);
}

int gpu_end(void)
{
    HRESULT status;
    if (!active) return 0;
    active = 0;
    status = ID2D1DCRenderTarget_EndDraw(target, NULL, NULL);
    if (FAILED(status)) {
        release_target(); /* A device loss requires a fresh target next time. */
        return 0;
    }
    return 1;
}

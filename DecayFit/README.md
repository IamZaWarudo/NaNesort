# ROOT decay fits for ³²Na and ³³Na

Run the commands from the NaNesort repository root. Use a fresh ROOT session for each isotope because both macros define `MYFit`, `Draw_fit`, and `searchinitPar`. The snippets keep the histogram and canvas in memory.

Both workflows use positive-time bins at the original bin width. They assume a uniformly binned `dtime` histogram in milliseconds with zero on a bin edge. The red curve is the sum of the individual Bateman components and the flat background.

| Fit | Parent half-life range | Fixed 1n and 2n fractions | Flat background | First positive bin |
| --- | --- | --- | --- | --- |
| ³²Na, `B2N/newPn` | 11–14 ms | 17% and 14% | Mean of the negative-time bins, held fixed | Excluded |
| ³³Na, `onlyflatbg` | 6–9 ms | 47% and 13% | Fitted | Included |

## ³²Na

### 1. Open ROOT and load the macro

```sh
root hist/mainMGM.root
```

At the ROOT prompt, enter:

```cpp
.L DecayFit/search_initPar/32Na/B2N/newPn/searchinitPar_Na32_onlyflatbg.C
```

### 2. Load the histogram, estimate the background, and fit

```cpp
TH1D *h32 = nullptr;
_file0->GetObject("A2/dtime", h32);
if (h32) h32->Print(); else std::cerr << "A2/dtime was not found\n";
```

Continue after `Print()` shows the intended histogram.

```cpp
int zero32 = h32->GetXaxis()->FindFixBin(0.0);
int last32 = h32->GetNbinsX();
int bins32 = last32 - zero32 + 1;
double end32 = h32->GetXaxis()->GetBinUpEdge(last32);
double bg32 = h32->Integral(1, zero32 - 1) / (zero32 - 1);
TH1D hpos32("hpos32", "^{32}Na decay;Time after implantation (ms);Counts per bin", bins32, 0.0, end32);
hpos32.SetDirectory(nullptr);
for (int i = 1; i <= bins32; ++i) hpos32.SetBinContent(i, h32->GetBinContent(zero32 + i - 1));

auto fit32 = searchinitPar(&hpos32, 1, -1, bg32);
std::cout << "T1/2(32Na) = " << fit32.first.at(1) << " ms\n";
std::cout << "P1n = " << 100 * fit32.first.at(5) << "%, P2n = " << 100 * fit32.first.at(7) << "% (fixed)\n";
std::cout << "Fixed background = " << bg32 << " counts/bin\n";
```

For `A2/dtime` in the current `mainMGM.root`, this setup gave about **353.818 counts per 1 ms bin** for the background and **12.262 ms** for the fitted half-life.

### 3. Draw the fit and components

Paste the entire block at the ROOT prompt, including the outer braces. The curves start after the skipped first bin.

```cpp
{
    const auto &p = fit32.first;
    const double p0n = 1.0 - p.at(5) - p.at(7);
    const double start = hpos32.GetXaxis()->GetBinUpEdge(1);

    auto *c = new GCanvas("c32_components_dark", "32Na decay components", 1100, 700);
   h32->GetXaxis()->UnZoom();
   h32->SetStats(false);
   h32->SetMinimum(0);
   h32->SetLineColor(kBlack);
   h32->SetLineWidth(2);
   h32->Draw("HIST");

    auto *leg = new TLegend(0.60, 0.53, 0.88, 0.88);
    leg->AddEntry(h32, "Data", "l");

    auto add = [&](TF1 *f, const char *label, const char *color, int style) {
        f->SetLineColor(TColor::GetColor(color));
        f->SetLineStyle(style);
        f->SetLineWidth(3);
        f->SetNpx(2000);
        f->Draw("SAME");
        leg->AddEntry(f, label, "l");
    };

    auto component = [&](const char *name, const char *label, const char *color,
                         double weight, std::initializer_list<double> halfLives) {
        const int n = static_cast<int>(halfLives.size());
        auto *f = new TF1(name, Draw_fit, start, end32, 4 + n);
        f->SetParameter(0, n);
        f->SetParameter(1, 0.0);     // Background is drawn separately
        f->SetParameter(2, weight);
        f->SetParameter(3, p.at(0)); // Shared parent amplitude
        int i = 4;
        for (double t12 : halfLives) f->SetParameter(i++, t12);
        add(f, label, color, 1);
    };

    component("c32_dark_na", "^{32}Na", "#17643D", 1.0,
              {p.at(1)});
    component("c32_dark_mg32", "^{32}Mg", "#8A205E", p0n,
              {p.at(1), p.at(2)});
    component("c32_dark_mg31", "^{31}Mg", "#146478", p.at(5),
              {p.at(1), p.at(3)});
    component("c32_dark_al32", "^{32}Al via ^{32}Mg", "#4F3885",
              p0n * (1.0 - p.at(8)), {p.at(1), p.at(2), p.at(4)});
    component("c32_dark_mg30", "^{30}Mg", "#985000", p.at(7),
              {p.at(1), p.at(6)});

    auto *bg = new TF1("c32_dark_bg", "[0]", start, end32);
    bg->SetParameter(0, p.at(9));
    add(bg, "Flat background", "#505050", 2);

    auto *total = new TF1("c32_dark_total", MYFit, start, end32, 10);
    for (int i = 0; i < 10; ++i) total->SetParameter(i, p.at(i));
    add(total, "Total fit", "#A51E25", 1);

    leg->Draw();
    c->Update();
}
```

Residual Plot

{
    auto plotResidual = [](const TH1D &hist, const std::vector<double> &par,
                           int firstBin, const char *canvasName, const char *title) {
        const int lastBin = hist.GetNbinsX();
        const double xmin = hist.GetXaxis()->GetBinLowEdge(firstBin);
        const double xmax = hist.GetXaxis()->GetBinUpEdge(lastBin);

        TF1 model("residual_model", MYFit, xmin, xmax, 10);
        for (int i = 0; i < 10; ++i)
            model.SetParameter(i, par.at(i));

        auto *residual = new TGraphErrors(lastBin - firstBin + 1);
        residual->SetTitle(title);
        residual->SetMarkerStyle(20);
        residual->SetMarkerSize(0.6);

        double ymax = 1.0;
        for (int bin = firstBin; bin <= lastBin; ++bin) {
            const double x = hist.GetBinCenter(bin);
            const double counts = hist.GetBinContent(bin);
            const double delta = counts - model.Eval(x);
            const double error = std::sqrt(counts);
            const int point = bin - firstBin;
            residual->SetPoint(point, x, delta);
            residual->SetPointError(point, 0.0, error);
            ymax = std::max(ymax, std::abs(delta) + error);
        }

        auto *canvas = new GCanvas(canvasName, canvasName, 1100, 450);
        auto *frame = canvas->DrawFrame(xmin, -1.1 * ymax, xmax, 1.1 * ymax);
        frame->SetTitle(title);

        auto *zero = new TLine(xmin, 0.0, xmax, 0.0);
        zero->SetLineStyle(2);
        zero->Draw();
        residual->Draw("LP X SAME");
        canvas->Update();
    };

    // 32Na starts at bin 2, matching the fit.
    plotResidual(hpos32, fit32.first, 2, "c32_residual",
                 "^{32}Na residuals;Time after implantation (ms);Data - fit (counts/bin)");

}



## ³³Na

### 1. Open ROOT and load the macro

```sh
root hist/mainMGM.root
```

At the ROOT prompt, enter:

```cpp
.L DecayFit/search_initPar/33Na/searchinitPar_Na33_onlyflatbg.C
```

### 2. Load the histogram and fit

Replace `YOUR_NA33_GATE` with the directory for your confirmed ³³Na PID gate.

```cpp
TH1D *h33 = nullptr;
_file0->GetObject("YOUR_NA33_GATE/dtime", h33);
if (h33) h33->Print(); else std::cerr << "Check the 33Na gate path\n";
```

Continue after `Print()` shows the intended histogram.

```cpp
int zero33 = h33->GetXaxis()->FindFixBin(0.0);
int last33 = h33->GetNbinsX();
int bins33 = last33 - zero33 + 1;
double end33 = h33->GetXaxis()->GetBinUpEdge(last33);
TH1D hpos33("hpos33", "^{33}Na decay;Time after implantation (ms);Counts per bin", bins33, 0.0, end33);
hpos33.SetDirectory(nullptr);
for (int i = 1; i <= bins33; ++i) hpos33.SetBinContent(i, h33->GetBinContent(zero33 + i - 1));

auto fit33 = searchinitPar(&hpos33, 1, -1);
std::cout << "T1/2(33Na) = " << fit33.first.at(1) << " ms\n";
std::cout << "P1n = " << 100 * fit33.first.at(7) << "%, P2n = " << 100 * fit33.first.at(8) << "% (fixed)\n";
std::cout << "Fitted background = " << fit33.first.at(9) << " counts/bin\n";
```

### 3. Draw the fit and components

Paste the entire block at the ROOT prompt, including the outer braces.

```cpp
{
    const auto &p = fit33.first;
    const double p1n = p.at(7);
    const double p2n = p.at(8);
    const double p0n = 1.0 - p1n - p2n;

    auto *c = new GCanvas("c33_components_dark", "33Na decay components", 1100, 700);
    h33->GetXaxis()->UnZoom();
    h33->SetStats(false);
    h33->SetMinimum(0);
    h33->SetLineColor(kBlack);
    h33->SetLineWidth(2);
    h33->Draw("HIST");

    auto *leg = new TLegend(0.57, 0.50, 0.88, 0.88);
    leg->AddEntry(&hpos33, "Data", "l");

    auto add = [&](TF1 *f, const char *label, const char *color, int style) {
        f->SetLineColor(TColor::GetColor(color));
        f->SetLineStyle(style);
        f->SetLineWidth(3);
        f->SetNpx(2000);
        f->Draw("SAME");
        leg->AddEntry(f, label, "l");
    };

    auto component = [&](const char *name, const char *label, const char *color,
                         double weight, std::initializer_list<double> halfLives) {
        const int n = static_cast<int>(halfLives.size());
        auto *f = new TF1(name, Draw_fit, 0.0, end33, 4 + n);
        f->SetParameter(0, n);
        f->SetParameter(1, 0.0);     // Background is drawn separately
        f->SetParameter(2, weight);
        f->SetParameter(3, p.at(0)); // Shared parent amplitude
        int i = 4;
        for (double t12 : halfLives) f->SetParameter(i++, t12);
        add(f, label, color, 1);
    };

    component("c33_na", "^{33}Na", "#17643D", 1.0,
              {p.at(1)});
    component("c33_mg33", "^{33}Mg", "#8A205E", p0n,
              {p.at(1), p.at(2)});
    component("c33_mg32", "^{32}Mg", "#146478", p1n,
              {p.at(1), p.at(3)});
    component("c33_mg31", "^{31}Mg", "#985000", p2n,
              {p.at(1), p.at(4)});
    component("c33_al33", "^{33}Al via ^{33}Mg", "#4F3885", p0n,
              {p.at(1), p.at(2), p.at(5)});
    component("c33_al32", "^{32}Al via ^{32}Mg", "#244B8A", p1n,
              {p.at(1), p.at(3), p.at(6)});

    auto *bg = new TF1("c33_dark_bg", "[0]", 0.0, end33);
    bg->SetParameter(0, p.at(9));
    add(bg, "Flat background", "#505050", 2);

    auto *total = new TF1("c33_dark_total", MYFit, 0.0, end33, 10);
    for (int i = 0; i < 10; ++i) total->SetParameter(i, p.at(i));
    add(total, "Total fit", "#A51E25", 1);

    leg->Draw();
    c->Update();
}
```
Residual

{
    auto plotResidual = [](const TH1D &hist, const std::vector<double> &par,
                           int firstBin, const char *canvasName, const char *title) {
        const int lastBin = hist.GetNbinsX();
        const double xmin = hist.GetXaxis()->GetBinLowEdge(firstBin);
        const double xmax = hist.GetXaxis()->GetBinUpEdge(lastBin);

        TF1 model("residual_model", MYFit, xmin, xmax, 10);
        for (int i = 0; i < 10; ++i)
            model.SetParameter(i, par.at(i));

        auto *residual = new TGraphErrors(lastBin - firstBin + 1);
        residual->SetTitle(title);
        residual->SetMarkerStyle(20);
        residual->SetMarkerSize(0.6);

        double ymax = 1.0;
        for (int bin = firstBin; bin <= lastBin; ++bin) {
            const double x = hist.GetBinCenter(bin);
            const double counts = hist.GetBinContent(bin);
            const double delta = counts - model.Eval(x);
            const double error = std::sqrt(counts);
            const int point = bin - firstBin;
            residual->SetPoint(point, x, delta);
            residual->SetPointError(point, 0.0, error);
            ymax = std::max(ymax, std::abs(delta) + error);
        }

        auto *canvas = new GCanvas(canvasName, canvasName, 1100, 450);
        auto *frame = canvas->DrawFrame(xmin, -1.1 * ymax, xmax, 1.1 * ymax);
        frame->SetTitle(title);

        auto *zero = new TLine(xmin, 0.0, xmax, 0.0);
        zero->SetLineStyle(2);
        zero->Draw();
        residual->Draw("LP X SAME");
        canvas->Update();
    };

    plotResidual(hpos33, fit33.first, 1, "c33_residual",
                "^{33}Na residuals;Time after implantation (ms);Data - fit (counts/bin)");
}


In both fits, the arguments `1, -1` keep the original binning and select the full positive-time copy. The drawing blocks use the histogram's actual time axis and the ten fitted or fixed values returned by the chosen macro. The macros can append a fit statistic to the returned vector. If a fitted half-life lands on a bound, report that the fit reached the limit.

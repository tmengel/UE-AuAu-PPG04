#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_1x1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:45 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.02956611,90.66667,0.6269878);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   Double_t xAxis[10] = {0, 5, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TProfile *p2_sigma_et_full_window_1x1 = new TProfile("p2_sigma_et_full_window_1x1","p2_sigma_et_full_window_1x1",9, xAxis   p2_sigma_et_full_window_1x1->SetBinEntries(1,43569);
   p2_sigma_et_full_window_1x1->SetBinEntries(2,55283);
   p2_sigma_et_full_window_1x1->SetBinEntries(3,110450);
   p2_sigma_et_full_window_1x1->SetBinEntries(4,110257);
   p2_sigma_et_full_window_1x1->SetBinEntries(5,110141);
   p2_sigma_et_full_window_1x1->SetBinEntries(6,109952);
   p2_sigma_et_full_window_1x1->SetBinEntries(7,110292);
   p2_sigma_et_full_window_1x1->SetBinEntries(8,110253);
   p2_sigma_et_full_window_1x1->SetBinEntries(9,110649);
   p2_sigma_et_full_window_1x1->SetBinEntries(10,154796);
   p2_sigma_et_full_window_1x1->SetBinContent(1,25017.72);
   p2_sigma_et_full_window_1x1->SetBinContent(2,29307);
   p2_sigma_et_full_window_1x1->SetBinContent(3,51037.2);
   p2_sigma_et_full_window_1x1->SetBinContent(4,42345.98);
   p2_sigma_et_full_window_1x1->SetBinContent(5,34853.89);
   p2_sigma_et_full_window_1x1->SetBinContent(6,28284.63);
   p2_sigma_et_full_window_1x1->SetBinContent(7,22871.66);
   p2_sigma_et_full_window_1x1->SetBinContent(8,18540.45);
   p2_sigma_et_full_window_1x1->SetBinContent(9,15590.72);
   p2_sigma_et_full_window_1x1->SetBinContent(10,18997.64);
   p2_sigma_et_full_window_1x1->SetBinError(1,120.0306);
   p2_sigma_et_full_window_1x1->SetBinError(2,124.8993);
   p2_sigma_et_full_window_1x1->SetBinError(3,154.1129);
   p2_sigma_et_full_window_1x1->SetBinError(4,128.1008);
   p2_sigma_et_full_window_1x1->SetBinError(5,105.6227);
   p2_sigma_et_full_window_1x1->SetBinError(6,85.90374);
   p2_sigma_et_full_window_1x1->SetBinError(7,69.4366);
   p2_sigma_et_full_window_1x1->SetBinError(8,56.29452);
   p2_sigma_et_full_window_1x1->SetBinError(9,47.16935);
   p2_sigma_et_full_window_1x1->SetBinError(10,48.44698);
   p2_sigma_et_full_window_1x1->SetEntries(1025642);
   p2_sigma_et_full_window_1x1->SetStats(0);
   p2_sigma_et_full_window_1x1->SetLineWidth(2);
   p2_sigma_et_full_window_1x1->SetMarkerStyle(20);
   p2_sigma_et_full_window_1x1->SetMarkerSize(1.2);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_1x1->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_1x1->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetTitle("#bar{#sigma}^{1x1} [GeV]");
   p2_sigma_et_full_window_1x1->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_1x1->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_1x1->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_1x1->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_1x1->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_1x1->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_1x1->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_1x1->Draw("");
   TLatex *   tex = new TLatex(0.45,0.85,"#it{#bf{sPHENIX}} Internal");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.8,"2024 Au+Au 200 GeV");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.45,0.75,"1x1 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

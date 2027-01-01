#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.02547163,90.66667,6.253195);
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
   
   TProfile *p2_sigma_et_full_window_7x8 = new TProfile("p2_sigma_et_full_window_7x8","p2_sigma_et_full_window_7x8",9, xAxis   p2_sigma_et_full_window_7x8->SetBinEntries(1,43569);
   p2_sigma_et_full_window_7x8->SetBinEntries(2,55283);
   p2_sigma_et_full_window_7x8->SetBinEntries(3,110450);
   p2_sigma_et_full_window_7x8->SetBinEntries(4,110257);
   p2_sigma_et_full_window_7x8->SetBinEntries(5,110141);
   p2_sigma_et_full_window_7x8->SetBinEntries(6,109952);
   p2_sigma_et_full_window_7x8->SetBinEntries(7,110292);
   p2_sigma_et_full_window_7x8->SetBinEntries(8,110253);
   p2_sigma_et_full_window_7x8->SetBinEntries(9,110649);
   p2_sigma_et_full_window_7x8->SetBinEntries(10,154796);
   p2_sigma_et_full_window_7x8->SetBinContent(1,248381.9);
   p2_sigma_et_full_window_7x8->SetBinContent(2,295342.9);
   p2_sigma_et_full_window_7x8->SetBinContent(3,523654.5);
   p2_sigma_et_full_window_7x8->SetBinContent(4,433531);
   p2_sigma_et_full_window_7x8->SetBinContent(5,347749.3);
   p2_sigma_et_full_window_7x8->SetBinContent(6,271217.2);
   p2_sigma_et_full_window_7x8->SetBinContent(7,209859.1);
   p2_sigma_et_full_window_7x8->SetBinContent(8,162742.6);
   p2_sigma_et_full_window_7x8->SetBinContent(9,131256.9);
   p2_sigma_et_full_window_7x8->SetBinContent(10,154068.1);
   p2_sigma_et_full_window_7x8->SetBinError(1,1200.689);
   p2_sigma_et_full_window_7x8->SetBinError(2,1268.804);
   p2_sigma_et_full_window_7x8->SetBinError(3,1595.612);
   p2_sigma_et_full_window_7x8->SetBinError(4,1325.619);
   p2_sigma_et_full_window_7x8->SetBinError(5,1065.931);
   p2_sigma_et_full_window_7x8->SetBinError(6,833.3344);
   p2_sigma_et_full_window_7x8->SetBinError(7,644.5175);
   p2_sigma_et_full_window_7x8->SetBinError(8,499.7828);
   p2_sigma_et_full_window_7x8->SetBinError(9,401.4216);
   p2_sigma_et_full_window_7x8->SetBinError(10,396.3583);
   p2_sigma_et_full_window_7x8->SetEntries(1025642);
   p2_sigma_et_full_window_7x8->SetStats(0);
   p2_sigma_et_full_window_7x8->SetLineWidth(2);
   p2_sigma_et_full_window_7x8->SetMarkerStyle(20);
   p2_sigma_et_full_window_7x8->SetMarkerSize(1.2);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitle("#bar{#sigma}^{7x8} [GeV]");
   p2_sigma_et_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_7x8->Draw("");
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
      tex = new TLatex(0.45,0.75,"7x8 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

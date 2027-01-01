#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_15x15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.08200206,90.66667,11.15677);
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
   
   TProfile *p2_sigma_et_full_window_15x15 = new TProfile("p2_sigma_et_full_window_15x15","p2_sigma_et_full_window_15x15",9, xAxis   p2_sigma_et_full_window_15x15->SetBinEntries(1,43569);
   p2_sigma_et_full_window_15x15->SetBinEntries(2,55283);
   p2_sigma_et_full_window_15x15->SetBinEntries(3,110450);
   p2_sigma_et_full_window_15x15->SetBinEntries(4,110257);
   p2_sigma_et_full_window_15x15->SetBinEntries(5,110141);
   p2_sigma_et_full_window_15x15->SetBinEntries(6,109952);
   p2_sigma_et_full_window_15x15->SetBinEntries(7,110292);
   p2_sigma_et_full_window_15x15->SetBinEntries(8,110253);
   p2_sigma_et_full_window_15x15->SetBinEntries(9,110649);
   p2_sigma_et_full_window_15x15->SetBinEntries(10,154796);
   p2_sigma_et_full_window_15x15->SetBinContent(1,442326.3);
   p2_sigma_et_full_window_15x15->SetBinContent(2,531601.3);
   p2_sigma_et_full_window_15x15->SetBinContent(3,955857.7);
   p2_sigma_et_full_window_15x15->SetBinContent(4,795127.5);
   p2_sigma_et_full_window_15x15->SetBinContent(5,630058.3);
   p2_sigma_et_full_window_15x15->SetBinContent(6,482082.5);
   p2_sigma_et_full_window_15x15->SetBinContent(7,365330.8);
   p2_sigma_et_full_window_15x15->SetBinContent(8,279043.5);
   p2_sigma_et_full_window_15x15->SetBinContent(9,222800.8);
   p2_sigma_et_full_window_15x15->SetBinContent(10,259553.4);
   p2_sigma_et_full_window_15x15->SetBinError(1,2209.685);
   p2_sigma_et_full_window_15x15->SetBinError(2,2363.423);
   p2_sigma_et_full_window_15x15->SetBinError(3,3017.462);
   p2_sigma_et_full_window_15x15->SetBinError(4,2521.707);
   p2_sigma_et_full_window_15x15->SetBinError(5,2004.64);
   p2_sigma_et_full_window_15x15->SetBinError(6,1536.399);
   p2_sigma_et_full_window_15x15->SetBinError(7,1163.331);
   p2_sigma_et_full_window_15x15->SetBinError(8,888.2709);
   p2_sigma_et_full_window_15x15->SetBinError(9,705.8328);
   p2_sigma_et_full_window_15x15->SetBinError(10,691.6077);
   p2_sigma_et_full_window_15x15->SetEntries(1025642);
   p2_sigma_et_full_window_15x15->SetStats(0);
   p2_sigma_et_full_window_15x15->SetLineWidth(2);
   p2_sigma_et_full_window_15x15->SetMarkerStyle(20);
   p2_sigma_et_full_window_15x15->SetMarkerSize(1.2);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_15x15->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_15x15->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetTitle("#bar{#sigma}^{15x15} [GeV]");
   p2_sigma_et_full_window_15x15->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_15x15->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_15x15->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_15x15->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_15x15->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_15x15->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_15x15->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_15x15->Draw("");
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
      tex = new TLatex(0.45,0.75,"15x15 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

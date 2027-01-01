#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_20x20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.07038513,90.66667,9.701166);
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
   
   TProfile *p2_sigma_et_full_window_20x20 = new TProfile("p2_sigma_et_full_window_20x20","p2_sigma_et_full_window_20x20",9, xAxis   p2_sigma_et_full_window_20x20->SetBinEntries(1,43565);
   p2_sigma_et_full_window_20x20->SetBinEntries(2,55279);
   p2_sigma_et_full_window_20x20->SetBinEntries(3,110447);
   p2_sigma_et_full_window_20x20->SetBinEntries(4,110257);
   p2_sigma_et_full_window_20x20->SetBinEntries(5,110141);
   p2_sigma_et_full_window_20x20->SetBinEntries(6,109952);
   p2_sigma_et_full_window_20x20->SetBinEntries(7,110292);
   p2_sigma_et_full_window_20x20->SetBinEntries(8,110253);
   p2_sigma_et_full_window_20x20->SetBinEntries(9,110649);
   p2_sigma_et_full_window_20x20->SetBinEntries(10,154796);
   p2_sigma_et_full_window_20x20->SetBinContent(1,384471.8);
   p2_sigma_et_full_window_20x20->SetBinContent(2,458417.6);
   p2_sigma_et_full_window_20x20->SetBinContent(3,818254.4);
   p2_sigma_et_full_window_20x20->SetBinContent(4,677964);
   p2_sigma_et_full_window_20x20->SetBinContent(5,538638.5);
   p2_sigma_et_full_window_20x20->SetBinContent(6,414375.1);
   p2_sigma_et_full_window_20x20->SetBinContent(7,316021.6);
   p2_sigma_et_full_window_20x20->SetBinContent(8,242139);
   p2_sigma_et_full_window_20x20->SetBinContent(9,193849.3);
   p2_sigma_et_full_window_20x20->SetBinContent(10,225302.6);
   p2_sigma_et_full_window_20x20->SetBinError(1,1955.881);
   p2_sigma_et_full_window_20x20->SetBinError(2,2077.571);
   p2_sigma_et_full_window_20x20->SetBinError(3,2633.383);
   p2_sigma_et_full_window_20x20->SetBinError(4,2191.821);
   p2_sigma_et_full_window_20x20->SetBinError(5,1746.847);
   p2_sigma_et_full_window_20x20->SetBinError(6,1345.893);
   p2_sigma_et_full_window_20x20->SetBinError(7,1025.42);
   p2_sigma_et_full_window_20x20->SetBinError(8,785.7505);
   p2_sigma_et_full_window_20x20->SetBinError(9,625.7288);
   p2_sigma_et_full_window_20x20->SetBinError(10,612.2712);
   p2_sigma_et_full_window_20x20->SetEntries(1025631);
   p2_sigma_et_full_window_20x20->SetStats(0);
   p2_sigma_et_full_window_20x20->SetLineWidth(2);
   p2_sigma_et_full_window_20x20->SetMarkerStyle(20);
   p2_sigma_et_full_window_20x20->SetMarkerSize(1.2);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_20x20->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_20x20->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetTitle("#bar{#sigma}^{20x20} [GeV]");
   p2_sigma_et_full_window_20x20->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_20x20->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_20x20->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_20x20->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_20x20->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_20x20->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_20x20->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_20x20->Draw("");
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
      tex = new TLatex(0.45,0.75,"20x20 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

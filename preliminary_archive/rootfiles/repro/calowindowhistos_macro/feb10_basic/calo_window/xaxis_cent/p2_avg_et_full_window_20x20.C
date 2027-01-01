#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_20x20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-68.19769,90.66667,386.4535);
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
   
   TProfile *p2_avg_et_full_window_20x20 = new TProfile("p2_avg_et_full_window_20x20","p2_avg_et_full_window_20x20",9, xAxis   p2_avg_et_full_window_20x20->SetBinEntries(1,43565);
   p2_avg_et_full_window_20x20->SetBinEntries(2,55279);
   p2_avg_et_full_window_20x20->SetBinEntries(3,110447);
   p2_avg_et_full_window_20x20->SetBinEntries(4,110257);
   p2_avg_et_full_window_20x20->SetBinEntries(5,110141);
   p2_avg_et_full_window_20x20->SetBinEntries(6,109952);
   p2_avg_et_full_window_20x20->SetBinEntries(7,110292);
   p2_avg_et_full_window_20x20->SetBinEntries(8,110253);
   p2_avg_et_full_window_20x20->SetBinEntries(9,110649);
   p2_avg_et_full_window_20x20->SetBinEntries(10,154796);
   p2_avg_et_full_window_20x20->SetBinContent(1,1.508408e+07);
   p2_avg_et_full_window_20x20->SetBinContent(2,1.618298e+07);
   p2_avg_et_full_window_20x20->SetBinContent(3,2.426837e+07);
   p2_avg_et_full_window_20x20->SetBinContent(4,1.638801e+07);
   p2_avg_et_full_window_20x20->SetBinContent(5,1.074974e+07);
   p2_avg_et_full_window_20x20->SetBinContent(6,6679685);
   p2_avg_et_full_window_20x20->SetBinContent(7,3879134);
   p2_avg_et_full_window_20x20->SetBinContent(8,2036488);
   p2_avg_et_full_window_20x20->SetBinContent(9,954005.6);
   p2_avg_et_full_window_20x20->SetBinContent(10,446051.2);
   p2_avg_et_full_window_20x20->SetBinError(1,72595.1);
   p2_avg_et_full_window_20x20->SetBinError(2,69308.81);
   p2_avg_et_full_window_20x20->SetBinError(3,73977.84);
   p2_avg_et_full_window_20x20->SetBinError(4,50189.34);
   p2_avg_et_full_window_20x20->SetBinError(5,33137.38);
   p2_avg_et_full_window_20x20->SetBinError(6,20801.67);
   p2_avg_et_full_window_20x20->SetBinError(7,12264.12);
   p2_avg_et_full_window_20x20->SetBinError(8,6639.732);
   p2_avg_et_full_window_20x20->SetBinError(9,3332.825);
   p2_avg_et_full_window_20x20->SetBinError(10,1748.352);
   p2_avg_et_full_window_20x20->SetEntries(1025631);
   p2_avg_et_full_window_20x20->SetStats(0);
   p2_avg_et_full_window_20x20->SetLineWidth(2);
   p2_avg_et_full_window_20x20->SetMarkerStyle(20);
   p2_avg_et_full_window_20x20->SetMarkerSize(1.2);
   p2_avg_et_full_window_20x20->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_20x20->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_20x20->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_20x20->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_20x20->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_20x20->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_20x20->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_20x20->GetYaxis()->SetTitle("#bar{#LT E_{T}^{20x20} #GT} [GeV]");
   p2_avg_et_full_window_20x20->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_20x20->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_20x20->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_20x20->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_20x20->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_20x20->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_20x20->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_20x20->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_20x20->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_20x20->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_20x20->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_20x20->Draw("");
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

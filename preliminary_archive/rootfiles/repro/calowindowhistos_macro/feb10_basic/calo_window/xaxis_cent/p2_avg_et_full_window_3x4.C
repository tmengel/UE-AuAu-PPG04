#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_3x4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:45 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-2.051435,90.66667,11.6248);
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
   
   TProfile *p2_avg_et_full_window_3x4 = new TProfile("p2_avg_et_full_window_3x4","p2_avg_et_full_window_3x4",9, xAxis   p2_avg_et_full_window_3x4->SetBinEntries(1,43569);
   p2_avg_et_full_window_3x4->SetBinEntries(2,55283);
   p2_avg_et_full_window_3x4->SetBinEntries(3,110450);
   p2_avg_et_full_window_3x4->SetBinEntries(4,110257);
   p2_avg_et_full_window_3x4->SetBinEntries(5,110141);
   p2_avg_et_full_window_3x4->SetBinEntries(6,109952);
   p2_avg_et_full_window_3x4->SetBinEntries(7,110292);
   p2_avg_et_full_window_3x4->SetBinEntries(8,110253);
   p2_avg_et_full_window_3x4->SetBinEntries(9,110649);
   p2_avg_et_full_window_3x4->SetBinEntries(10,154796);
   p2_avg_et_full_window_3x4->SetBinContent(1,453794.7);
   p2_avg_et_full_window_3x4->SetBinContent(2,487015.6);
   p2_avg_et_full_window_3x4->SetBinContent(3,730392.5);
   p2_avg_et_full_window_3x4->SetBinContent(4,493230.6);
   p2_avg_et_full_window_3x4->SetBinContent(5,323841.9);
   p2_avg_et_full_window_3x4->SetBinContent(6,201238.8);
   p2_avg_et_full_window_3x4->SetBinContent(7,116862.3);
   p2_avg_et_full_window_3x4->SetBinContent(8,61413.63);
   p2_avg_et_full_window_3x4->SetBinContent(9,28788.08);
   p2_avg_et_full_window_3x4->SetBinContent(10,13465.34);
   p2_avg_et_full_window_3x4->SetBinError(1,2182.664);
   p2_avg_et_full_window_3x4->SetBinError(2,2084.178);
   p2_avg_et_full_window_3x4->SetBinError(3,2224.091);
   p2_avg_et_full_window_3x4->SetBinError(4,1508.083);
   p2_avg_et_full_window_3x4->SetBinError(5,995.9999);
   p2_avg_et_full_window_3x4->SetBinError(6,624.5925);
   p2_avg_et_full_window_3x4->SetBinError(7,367.5035);
   p2_avg_et_full_window_3x4->SetBinError(8,198.1238);
   p2_avg_et_full_window_3x4->SetBinError(9,97.92162);
   p2_avg_et_full_window_3x4->SetBinError(10,47.62676);
   p2_avg_et_full_window_3x4->SetEntries(1025642);
   p2_avg_et_full_window_3x4->SetStats(0);
   p2_avg_et_full_window_3x4->SetLineWidth(2);
   p2_avg_et_full_window_3x4->SetMarkerStyle(20);
   p2_avg_et_full_window_3x4->SetMarkerSize(1.2);
   p2_avg_et_full_window_3x4->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_3x4->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_3x4->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_3x4->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_3x4->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_3x4->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_3x4->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_3x4->GetYaxis()->SetTitle("#bar{#LT E_{T}^{3x4} #GT} [GeV]");
   p2_avg_et_full_window_3x4->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_3x4->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_3x4->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_3x4->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_3x4->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_3x4->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_3x4->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_3x4->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_3x4->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_3x4->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_3x4->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_3x4->Draw("");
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
      tex = new TLatex(0.45,0.75,"3x4 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

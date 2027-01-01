#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-9.497561,90.66667,53.81951);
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
   
   TProfile *p2_avg_et_full_window_7x8 = new TProfile("p2_avg_et_full_window_7x8","p2_avg_et_full_window_7x8",9, xAxis   p2_avg_et_full_window_7x8->SetBinEntries(1,43569);
   p2_avg_et_full_window_7x8->SetBinEntries(2,55283);
   p2_avg_et_full_window_7x8->SetBinEntries(3,110450);
   p2_avg_et_full_window_7x8->SetBinEntries(4,110257);
   p2_avg_et_full_window_7x8->SetBinEntries(5,110141);
   p2_avg_et_full_window_7x8->SetBinEntries(6,109952);
   p2_avg_et_full_window_7x8->SetBinEntries(7,110292);
   p2_avg_et_full_window_7x8->SetBinEntries(8,110253);
   p2_avg_et_full_window_7x8->SetBinEntries(9,110649);
   p2_avg_et_full_window_7x8->SetBinEntries(10,154796);
   p2_avg_et_full_window_7x8->SetBinContent(1,2100925);
   p2_avg_et_full_window_7x8->SetBinContent(2,2253976);
   p2_avg_et_full_window_7x8->SetBinContent(3,3378511);
   p2_avg_et_full_window_7x8->SetBinContent(4,2279735);
   p2_avg_et_full_window_7x8->SetBinContent(5,1495456);
   p2_avg_et_full_window_7x8->SetBinContent(6,928330);
   p2_avg_et_full_window_7x8->SetBinContent(7,538572.7);
   p2_avg_et_full_window_7x8->SetBinContent(8,282674.5);
   p2_avg_et_full_window_7x8->SetBinContent(9,132279.3);
   p2_avg_et_full_window_7x8->SetBinContent(10,61754.73);
   p2_avg_et_full_window_7x8->SetBinError(1,10106.42);
   p2_avg_et_full_window_7x8->SetBinError(2,9647.665);
   p2_avg_et_full_window_7x8->SetBinError(3,10290.35);
   p2_avg_et_full_window_7x8->SetBinError(4,6973.047);
   p2_avg_et_full_window_7x8->SetBinError(5,4601.982);
   p2_avg_et_full_window_7x8->SetBinError(6,2883.925);
   p2_avg_et_full_window_7x8->SetBinError(7,1696.283);
   p2_avg_et_full_window_7x8->SetBinError(8,914.6209);
   p2_avg_et_full_window_7x8->SetBinError(9,453.0334);
   p2_avg_et_full_window_7x8->SetBinError(10,223.6687);
   p2_avg_et_full_window_7x8->SetEntries(1025642);
   p2_avg_et_full_window_7x8->SetStats(0);
   p2_avg_et_full_window_7x8->SetLineWidth(2);
   p2_avg_et_full_window_7x8->SetMarkerStyle(20);
   p2_avg_et_full_window_7x8->SetMarkerSize(1.2);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitle("#bar{#LT E_{T}^{7x8} #GT} [GeV]");
   p2_avg_et_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_7x8->Draw("");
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

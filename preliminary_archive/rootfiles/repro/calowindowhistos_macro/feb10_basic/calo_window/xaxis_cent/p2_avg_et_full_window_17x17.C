#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_17x17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-48.9779,90.66667,277.5414);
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
   
   TProfile *p2_avg_et_full_window_17x17 = new TProfile("p2_avg_et_full_window_17x17","p2_avg_et_full_window_17x17",9, xAxis   p2_avg_et_full_window_17x17->SetBinEntries(1,43568);
   p2_avg_et_full_window_17x17->SetBinEntries(2,55283);
   p2_avg_et_full_window_17x17->SetBinEntries(3,110450);
   p2_avg_et_full_window_17x17->SetBinEntries(4,110257);
   p2_avg_et_full_window_17x17->SetBinEntries(5,110141);
   p2_avg_et_full_window_17x17->SetBinEntries(6,109952);
   p2_avg_et_full_window_17x17->SetBinEntries(7,110292);
   p2_avg_et_full_window_17x17->SetBinEntries(8,110253);
   p2_avg_et_full_window_17x17->SetBinEntries(9,110649);
   p2_avg_et_full_window_17x17->SetBinEntries(10,154796);
   p2_avg_et_full_window_17x17->SetBinContent(1,1.083377e+07);
   p2_avg_et_full_window_17x17->SetBinContent(2,1.162098e+07);
   p2_avg_et_full_window_17x17->SetBinContent(3,1.742058e+07);
   p2_avg_et_full_window_17x17->SetBinContent(4,1.17579e+07);
   p2_avg_et_full_window_17x17->SetBinContent(5,7709241);
   p2_avg_et_full_window_17x17->SetBinContent(6,4786461);
   p2_avg_et_full_window_17x17->SetBinContent(7,2777719);
   p2_avg_et_full_window_17x17->SetBinContent(8,1457204);
   p2_avg_et_full_window_17x17->SetBinContent(9,681935.3);
   p2_avg_et_full_window_17x17->SetBinContent(10,318414.4);
   p2_avg_et_full_window_17x17->SetBinError(1,52137.18);
   p2_avg_et_full_window_17x17->SetBinError(2,49768.88);
   p2_avg_et_full_window_17x17->SetBinError(3,53104.4);
   p2_avg_et_full_window_17x17->SetBinError(4,36011.97);
   p2_avg_et_full_window_17x17->SetBinError(5,23766.83);
   p2_avg_et_full_window_17x17->SetBinError(6,14907.67);
   p2_avg_et_full_window_17x17->SetBinError(7,8782.837);
   p2_avg_et_full_window_17x17->SetBinError(8,4750.013);
   p2_avg_et_full_window_17x17->SetBinError(9,2379.076);
   p2_avg_et_full_window_17x17->SetBinError(10,1239.03);
   p2_avg_et_full_window_17x17->SetEntries(1025641);
   p2_avg_et_full_window_17x17->SetStats(0);
   p2_avg_et_full_window_17x17->SetLineWidth(2);
   p2_avg_et_full_window_17x17->SetMarkerStyle(20);
   p2_avg_et_full_window_17x17->SetMarkerSize(1.2);
   p2_avg_et_full_window_17x17->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_17x17->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_17x17->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_17x17->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_17x17->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_17x17->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_17x17->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_17x17->GetYaxis()->SetTitle("#bar{#LT E_{T}^{17x17} #GT} [GeV]");
   p2_avg_et_full_window_17x17->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_17x17->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_17x17->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_17x17->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_17x17->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_17x17->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_17x17->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_17x17->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_17x17->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_17x17->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_17x17->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_17x17->Draw("");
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
      tex = new TLatex(0.45,0.75,"17x17 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

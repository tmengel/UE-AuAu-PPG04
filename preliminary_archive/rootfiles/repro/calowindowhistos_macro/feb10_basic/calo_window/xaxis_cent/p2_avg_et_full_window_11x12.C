#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_11x12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-22.33706,90.66667,126.5767);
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
   
   TProfile *p2_avg_et_full_window_11x12 = new TProfile("p2_avg_et_full_window_11x12","p2_avg_et_full_window_11x12",9, xAxis   p2_avg_et_full_window_11x12->SetBinEntries(1,43569);
   p2_avg_et_full_window_11x12->SetBinEntries(2,55283);
   p2_avg_et_full_window_11x12->SetBinEntries(3,110450);
   p2_avg_et_full_window_11x12->SetBinEntries(4,110257);
   p2_avg_et_full_window_11x12->SetBinEntries(5,110141);
   p2_avg_et_full_window_11x12->SetBinEntries(6,109952);
   p2_avg_et_full_window_11x12->SetBinEntries(7,110292);
   p2_avg_et_full_window_11x12->SetBinEntries(8,110253);
   p2_avg_et_full_window_11x12->SetBinEntries(9,110649);
   p2_avg_et_full_window_11x12->SetBinEntries(10,154796);
   p2_avg_et_full_window_11x12->SetBinContent(1,4941078);
   p2_avg_et_full_window_11x12->SetBinContent(2,5300616);
   p2_avg_et_full_window_11x12->SetBinContent(3,7943782);
   p2_avg_et_full_window_11x12->SetBinContent(4,5359393);
   p2_avg_et_full_window_11x12->SetBinContent(5,3514197);
   p2_avg_et_full_window_11x12->SetBinContent(6,2181016);
   p2_avg_et_full_window_11x12->SetBinContent(7,1265007);
   p2_avg_et_full_window_11x12->SetBinContent(8,663562.5);
   p2_avg_et_full_window_11x12->SetBinContent(9,310368.2);
   p2_avg_et_full_window_11x12->SetBinContent(10,144923.3);
   p2_avg_et_full_window_11x12->SetBinError(1,23771.88);
   p2_avg_et_full_window_11x12->SetBinError(2,22691.88);
   p2_avg_et_full_window_11x12->SetBinError(3,24200.68);
   p2_avg_et_full_window_11x12->SetBinError(4,16398.55);
   p2_avg_et_full_window_11x12->SetBinError(5,10819.35);
   p2_avg_et_full_window_11x12->SetBinError(6,6780.149);
   p2_avg_et_full_window_11x12->SetBinError(7,3988.786);
   p2_avg_et_full_window_11x12->SetBinError(8,2151.642);
   p2_avg_et_full_window_11x12->SetBinError(9,1068.455);
   p2_avg_et_full_window_11x12->SetBinError(10,535.1056);
   p2_avg_et_full_window_11x12->SetEntries(1025642);
   p2_avg_et_full_window_11x12->SetStats(0);
   p2_avg_et_full_window_11x12->SetLineWidth(2);
   p2_avg_et_full_window_11x12->SetMarkerStyle(20);
   p2_avg_et_full_window_11x12->SetMarkerSize(1.2);
   p2_avg_et_full_window_11x12->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_11x12->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_11x12->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_11x12->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_11x12->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_11x12->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_11x12->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_11x12->GetYaxis()->SetTitle("#bar{#LT E_{T}^{11x12} #GT} [GeV]");
   p2_avg_et_full_window_11x12->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_11x12->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_11x12->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_11x12->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_11x12->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_11x12->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_11x12->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_11x12->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_11x12->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_11x12->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_11x12->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_11x12->Draw("");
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
      tex = new TLatex(0.45,0.75,"11x12 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

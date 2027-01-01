#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_15x15()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:47 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-38.08232,90.66667,215.7998);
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
   
   TProfile *p2_avg_et_full_window_15x15 = new TProfile("p2_avg_et_full_window_15x15","p2_avg_et_full_window_15x15",9, xAxis   p2_avg_et_full_window_15x15->SetBinEntries(1,43569);
   p2_avg_et_full_window_15x15->SetBinEntries(2,55283);
   p2_avg_et_full_window_15x15->SetBinEntries(3,110450);
   p2_avg_et_full_window_15x15->SetBinEntries(4,110257);
   p2_avg_et_full_window_15x15->SetBinEntries(5,110141);
   p2_avg_et_full_window_15x15->SetBinEntries(6,109952);
   p2_avg_et_full_window_15x15->SetBinEntries(7,110292);
   p2_avg_et_full_window_15x15->SetBinEntries(8,110253);
   p2_avg_et_full_window_15x15->SetBinEntries(9,110649);
   p2_avg_et_full_window_15x15->SetBinEntries(10,154796);
   p2_avg_et_full_window_15x15->SetBinContent(1,8423905);
   p2_avg_et_full_window_15x15->SetBinContent(2,9035814);
   p2_avg_et_full_window_15x15->SetBinContent(3,1.354276e+07);
   p2_avg_et_full_window_15x15->SetBinContent(4,9138810);
   p2_avg_et_full_window_15x15->SetBinContent(5,5991082);
   p2_avg_et_full_window_15x15->SetBinContent(6,3718534);
   p2_avg_et_full_window_15x15->SetBinContent(7,2157131);
   p2_avg_et_full_window_15x15->SetBinContent(8,1131594);
   p2_avg_et_full_window_15x15->SetBinContent(9,529339.3);
   p2_avg_et_full_window_15x15->SetBinContent(10,247075.6);
   p2_avg_et_full_window_15x15->SetBinError(1,40537.96);
   p2_avg_et_full_window_15x15->SetBinError(2,38695.75);
   p2_avg_et_full_window_15x15->SetBinError(3,41281.01);
   p2_avg_et_full_window_15x15->SetBinError(4,27987.89);
   p2_avg_et_full_window_15x15->SetBinError(5,18467.85);
   p2_avg_et_full_window_15x15->SetBinError(6,11579.65);
   p2_avg_et_full_window_15x15->SetBinError(7,6819.111);
   p2_avg_et_full_window_15x15->SetBinError(8,3686.621);
   p2_avg_et_full_window_15x15->SetBinError(9,1843.722);
   p2_avg_et_full_window_15x15->SetBinError(10,954.5522);
   p2_avg_et_full_window_15x15->SetEntries(1025642);
   p2_avg_et_full_window_15x15->SetStats(0);
   p2_avg_et_full_window_15x15->SetLineWidth(2);
   p2_avg_et_full_window_15x15->SetMarkerStyle(20);
   p2_avg_et_full_window_15x15->SetMarkerSize(1.2);
   p2_avg_et_full_window_15x15->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_15x15->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_15x15->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_15x15->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_15x15->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_15x15->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_15x15->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_15x15->GetYaxis()->SetTitle("#bar{#LT E_{T}^{15x15} #GT} [GeV]");
   p2_avg_et_full_window_15x15->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_15x15->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_15x15->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_15x15->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_15x15->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_15x15->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_15x15->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_15x15->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_15x15->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_15x15->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_15x15->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_15x15->Draw("");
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

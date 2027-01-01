#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_17x17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-48.93787,90.66667,277.3146);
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
   
   TProfile *p2_avg_et_full_window_17x17 = new TProfile("p2_avg_et_full_window_17x17","p2_avg_et_full_window_17x17",9, xAxis   p2_avg_et_full_window_17x17->SetBinEntries(1,41515);
   p2_avg_et_full_window_17x17->SetBinEntries(2,53489);
   p2_avg_et_full_window_17x17->SetBinEntries(3,108849);
   p2_avg_et_full_window_17x17->SetBinEntries(4,110276);
   p2_avg_et_full_window_17x17->SetBinEntries(5,110721);
   p2_avg_et_full_window_17x17->SetBinEntries(6,110995);
   p2_avg_et_full_window_17x17->SetBinEntries(7,111325);
   p2_avg_et_full_window_17x17->SetBinEntries(8,111428);
   p2_avg_et_full_window_17x17->SetBinEntries(9,111906);
   p2_avg_et_full_window_17x17->SetBinEntries(10,156604);
   p2_avg_et_full_window_17x17->SetBinContent(1,1.031471e+07);
   p2_avg_et_full_window_17x17->SetBinContent(2,1.123263e+07);
   p2_avg_et_full_window_17x17->SetBinContent(3,1.714762e+07);
   p2_avg_et_full_window_17x17->SetBinContent(4,1.17537e+07);
   p2_avg_et_full_window_17x17->SetBinContent(5,7746443);
   p2_avg_et_full_window_17x17->SetBinContent(6,4831246);
   p2_avg_et_full_window_17x17->SetBinContent(7,2803564);
   p2_avg_et_full_window_17x17->SetBinContent(8,1472740);
   p2_avg_et_full_window_17x17->SetBinContent(9,689750.8);
   p2_avg_et_full_window_17x17->SetBinContent(10,322240);
   p2_avg_et_full_window_17x17->SetBinError(1,50851.96);
   p2_avg_et_full_window_17x17->SetBinError(2,48905.45);
   p2_avg_et_full_window_17x17->SetBinError(3,52656.15);
   p2_avg_et_full_window_17x17->SetBinError(4,35996.9);
   p2_avg_et_full_window_17x17->SetBinError(5,23819.31);
   p2_avg_et_full_window_17x17->SetBinError(6,14976.05);
   p2_avg_et_full_window_17x17->SetBinError(7,8823.437);
   p2_avg_et_full_window_17x17->SetBinError(8,4775.184);
   p2_avg_et_full_window_17x17->SetBinError(9,2392.829);
   p2_avg_et_full_window_17x17->SetBinError(10,1246.208);
   p2_avg_et_full_window_17x17->SetEntries(1027108);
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

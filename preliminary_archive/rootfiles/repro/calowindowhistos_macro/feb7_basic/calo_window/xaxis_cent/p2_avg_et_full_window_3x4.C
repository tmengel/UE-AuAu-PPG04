#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_3x4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-2.049803,90.66667,11.61555);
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
   
   TProfile *p2_avg_et_full_window_3x4 = new TProfile("p2_avg_et_full_window_3x4","p2_avg_et_full_window_3x4",9, xAxis   p2_avg_et_full_window_3x4->SetBinEntries(1,41515);
   p2_avg_et_full_window_3x4->SetBinEntries(2,53489);
   p2_avg_et_full_window_3x4->SetBinEntries(3,108849);
   p2_avg_et_full_window_3x4->SetBinEntries(4,110276);
   p2_avg_et_full_window_3x4->SetBinEntries(5,110721);
   p2_avg_et_full_window_3x4->SetBinEntries(6,110995);
   p2_avg_et_full_window_3x4->SetBinEntries(7,111325);
   p2_avg_et_full_window_3x4->SetBinEntries(8,111428);
   p2_avg_et_full_window_3x4->SetBinEntries(9,111906);
   p2_avg_et_full_window_3x4->SetBinEntries(10,156604);
   p2_avg_et_full_window_3x4->SetBinContent(1,432052.4);
   p2_avg_et_full_window_3x4->SetBinContent(2,470725.2);
   p2_avg_et_full_window_3x4->SetBinContent(3,718938.3);
   p2_avg_et_full_window_3x4->SetBinContent(4,493040.6);
   p2_avg_et_full_window_3x4->SetBinContent(5,325401.8);
   p2_avg_et_full_window_3x4->SetBinContent(6,203117.7);
   p2_avg_et_full_window_3x4->SetBinContent(7,117948.5);
   p2_avg_et_full_window_3x4->SetBinContent(8,62069.49);
   p2_avg_et_full_window_3x4->SetBinContent(9,29118.49);
   p2_avg_et_full_window_3x4->SetBinContent(10,13626.35);
   p2_avg_et_full_window_3x4->SetBinError(1,2128.894);
   p2_avg_et_full_window_3x4->SetBinError(2,2047.952);
   p2_avg_et_full_window_3x4->SetBinError(3,2205.272);
   p2_avg_et_full_window_3x4->SetBinError(4,1507.402);
   p2_avg_et_full_window_3x4->SetBinError(5,998.1875);
   p2_avg_et_full_window_3x4->SetBinError(6,627.4468);
   p2_avg_et_full_window_3x4->SetBinError(7,369.196);
   p2_avg_et_full_window_3x4->SetBinError(8,199.1739);
   p2_avg_et_full_window_3x4->SetBinError(9,98.49252);
   p2_avg_et_full_window_3x4->SetBinError(10,47.90561);
   p2_avg_et_full_window_3x4->SetEntries(1027108);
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

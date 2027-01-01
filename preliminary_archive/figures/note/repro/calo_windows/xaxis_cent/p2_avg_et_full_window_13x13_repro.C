#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_avg_et_full_window_13x13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-28.59619,90.66667,162.0451);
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
   
   TProfile *p2_avg_et_full_window_13x13 = new TProfile("p2_avg_et_full_window_13x13","p2_avg_et_full_window_13x13",9, xAxis   p2_avg_et_full_window_13x13->SetBinEntries(1,41515);
   p2_avg_et_full_window_13x13->SetBinEntries(2,53489);
   p2_avg_et_full_window_13x13->SetBinEntries(3,108849);
   p2_avg_et_full_window_13x13->SetBinEntries(4,110276);
   p2_avg_et_full_window_13x13->SetBinEntries(5,110721);
   p2_avg_et_full_window_13x13->SetBinEntries(6,110995);
   p2_avg_et_full_window_13x13->SetBinEntries(7,111325);
   p2_avg_et_full_window_13x13->SetBinEntries(8,111428);
   p2_avg_et_full_window_13x13->SetBinEntries(9,111906);
   p2_avg_et_full_window_13x13->SetBinEntries(10,156604);
   p2_avg_et_full_window_13x13->SetBinContent(1,6027334);
   p2_avg_et_full_window_13x13->SetBinContent(2,6564254);
   p2_avg_et_full_window_13x13->SetBinContent(3,1.001868e+07);
   p2_avg_et_full_window_13x13->SetBinContent(4,6865140);
   p2_avg_et_full_window_13x13->SetBinContent(5,4524839);
   p2_avg_et_full_window_13x13->SetBinContent(6,2821153);
   p2_avg_et_full_window_13x13->SetBinContent(7,1636393);
   p2_avg_et_full_window_13x13->SetBinContent(8,859667.1);
   p2_avg_et_full_window_13x13->SetBinContent(9,402453.2);
   p2_avg_et_full_window_13x13->SetBinContent(10,188032.5);
   p2_avg_et_full_window_13x13->SetBinError(1,29708.25);
   p2_avg_et_full_window_13x13->SetBinError(2,28570.63);
   p2_avg_et_full_window_13x13->SetBinError(3,30749.05);
   p2_avg_et_full_window_13x13->SetBinError(4,21008);
   p2_avg_et_full_window_13x13->SetBinError(5,13897.66);
   p2_avg_et_full_window_13x13->SetBinError(6,8731.407);
   p2_avg_et_full_window_13x13->SetBinError(7,5138.255);
   p2_avg_et_full_window_13x13->SetBinError(8,2775.137);
   p2_avg_et_full_window_13x13->SetBinError(9,1380.813);
   p2_avg_et_full_window_13x13->SetBinError(10,696.5497);
   p2_avg_et_full_window_13x13->SetEntries(1027108);
   p2_avg_et_full_window_13x13->SetStats(0);
   p2_avg_et_full_window_13x13->SetLineWidth(2);
   p2_avg_et_full_window_13x13->SetMarkerStyle(20);
   p2_avg_et_full_window_13x13->SetMarkerSize(1.2);
   p2_avg_et_full_window_13x13->GetXaxis()->SetTitle("Centrality [%]");
   p2_avg_et_full_window_13x13->GetXaxis()->SetNdivisions(505);
   p2_avg_et_full_window_13x13->GetXaxis()->SetLabelFont(42);
   p2_avg_et_full_window_13x13->GetXaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_13x13->GetXaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_13x13->GetXaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_13x13->GetXaxis()->SetTitleFont(42);
   p2_avg_et_full_window_13x13->GetYaxis()->SetTitle("#bar{#LT E_{T}^{13x13} #GT} [GeV]");
   p2_avg_et_full_window_13x13->GetYaxis()->SetNdivisions(505);
   p2_avg_et_full_window_13x13->GetYaxis()->SetLabelFont(42);
   p2_avg_et_full_window_13x13->GetYaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_13x13->GetYaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_13x13->GetYaxis()->SetTitleOffset(1.4);
   p2_avg_et_full_window_13x13->GetYaxis()->SetTitleFont(42);
   p2_avg_et_full_window_13x13->GetZaxis()->SetLabelFont(42);
   p2_avg_et_full_window_13x13->GetZaxis()->SetLabelSize(0.05);
   p2_avg_et_full_window_13x13->GetZaxis()->SetTitleSize(0.05);
   p2_avg_et_full_window_13x13->GetZaxis()->SetTitleOffset(1);
   p2_avg_et_full_window_13x13->GetZaxis()->SetTitleFont(42);
   p2_avg_et_full_window_13x13->Draw("");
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
      tex = new TLatex(0.45,0.75,"13x13 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

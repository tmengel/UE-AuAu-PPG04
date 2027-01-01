#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_9x10()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.01092391,90.66667,8.074185);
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
   
   TProfile *p2_sigma_et_full_window_9x10 = new TProfile("p2_sigma_et_full_window_9x10","p2_sigma_et_full_window_9x10",9, xAxis   p2_sigma_et_full_window_9x10->SetBinEntries(1,41515);
   p2_sigma_et_full_window_9x10->SetBinEntries(2,53489);
   p2_sigma_et_full_window_9x10->SetBinEntries(3,108849);
   p2_sigma_et_full_window_9x10->SetBinEntries(4,110276);
   p2_sigma_et_full_window_9x10->SetBinEntries(5,110721);
   p2_sigma_et_full_window_9x10->SetBinEntries(6,110995);
   p2_sigma_et_full_window_9x10->SetBinEntries(7,111325);
   p2_sigma_et_full_window_9x10->SetBinEntries(8,111428);
   p2_sigma_et_full_window_9x10->SetBinEntries(9,111906);
   p2_sigma_et_full_window_9x10->SetBinEntries(10,156604);
   p2_sigma_et_full_window_9x10->SetBinContent(1,305376);
   p2_sigma_et_full_window_9x10->SetBinContent(2,370803.1);
   p2_sigma_et_full_window_9x10->SetBinContent(3,674612.8);
   p2_sigma_et_full_window_9x10->SetBinContent(4,567969.3);
   p2_sigma_et_full_window_9x10->SetBinContent(5,455290.9);
   p2_sigma_et_full_window_9x10->SetBinContent(6,353250.9);
   p2_sigma_et_full_window_9x10->SetBinContent(7,270628.7);
   p2_sigma_et_full_window_9x10->SetBinContent(8,208532);
   p2_sigma_et_full_window_9x10->SetBinContent(9,167427.1);
   p2_sigma_et_full_window_9x10->SetBinContent(10,196036);
   p2_sigma_et_full_window_9x10->SetBinError(1,1520.196);
   p2_sigma_et_full_window_9x10->SetBinError(2,1628.518);
   p2_sigma_et_full_window_9x10->SetBinError(3,2083.172);
   p2_sigma_et_full_window_9x10->SetBinError(4,1748.031);
   p2_sigma_et_full_window_9x10->SetBinError(5,1401.408);
   p2_sigma_et_full_window_9x10->SetBinError(6,1087.462);
   p2_sigma_et_full_window_9x10->SetBinError(7,832.4901);
   p2_sigma_et_full_window_9x10->SetBinError(8,640.7499);
   p2_sigma_et_full_window_9x10->SetBinError(9,511.9108);
   p2_sigma_et_full_window_9x10->SetBinError(10,503.9461);
   p2_sigma_et_full_window_9x10->SetEntries(1027108);
   p2_sigma_et_full_window_9x10->SetStats(0);
   p2_sigma_et_full_window_9x10->SetLineWidth(2);
   p2_sigma_et_full_window_9x10->SetMarkerStyle(20);
   p2_sigma_et_full_window_9x10->SetMarkerSize(1.2);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_9x10->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_9x10->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetTitle("#bar{#sigma}^{9x10} [GeV]");
   p2_sigma_et_full_window_9x10->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_9x10->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_9x10->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_9x10->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_9x10->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_9x10->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_9x10->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_9x10->Draw("");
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
      tex = new TLatex(0.45,0.75,"9x10 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_et_full_window_11x12()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.05968841,90.66667,9.776654);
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
   
   TProfile *p2_sigma_et_full_window_11x12 = new TProfile("p2_sigma_et_full_window_11x12","p2_sigma_et_full_window_11x12",9, xAxis   p2_sigma_et_full_window_11x12->SetBinEntries(1,41515);
   p2_sigma_et_full_window_11x12->SetBinEntries(2,53489);
   p2_sigma_et_full_window_11x12->SetBinEntries(3,108849);
   p2_sigma_et_full_window_11x12->SetBinEntries(4,110276);
   p2_sigma_et_full_window_11x12->SetBinEntries(5,110721);
   p2_sigma_et_full_window_11x12->SetBinEntries(6,110995);
   p2_sigma_et_full_window_11x12->SetBinEntries(7,111325);
   p2_sigma_et_full_window_11x12->SetBinEntries(8,111428);
   p2_sigma_et_full_window_11x12->SetBinEntries(9,111906);
   p2_sigma_et_full_window_11x12->SetBinEntries(10,156604);
   p2_sigma_et_full_window_11x12->SetBinContent(1,369537.4);
   p2_sigma_et_full_window_11x12->SetBinContent(2,450829.6);
   p2_sigma_et_full_window_11x12->SetBinContent(3,825009);
   p2_sigma_et_full_window_11x12->SetBinContent(4,695733.4);
   p2_sigma_et_full_window_11x12->SetBinContent(5,554972.6);
   p2_sigma_et_full_window_11x12->SetBinContent(6,427205.6);
   p2_sigma_et_full_window_11x12->SetBinContent(7,324496.2);
   p2_sigma_et_full_window_11x12->SetBinContent(8,248428.1);
   p2_sigma_et_full_window_11x12->SetBinContent(9,198512.9);
   p2_sigma_et_full_window_11x12->SetBinContent(10,231758.7);
   p2_sigma_et_full_window_11x12->SetBinError(1,1850.252);
   p2_sigma_et_full_window_11x12->SetBinError(2,1992.015);
   p2_sigma_et_full_window_11x12->SetBinError(3,2563.737);
   p2_sigma_et_full_window_11x12->SetBinError(4,2155.698);
   p2_sigma_et_full_window_11x12->SetBinError(5,1720.09);
   p2_sigma_et_full_window_11x12->SetBinError(6,1324.213);
   p2_sigma_et_full_window_11x12->SetBinError(7,1004.92);
   p2_sigma_et_full_window_11x12->SetBinError(8,768.2275);
   p2_sigma_et_full_window_11x12->SetBinError(9,610.681);
   p2_sigma_et_full_window_11x12->SetBinError(10,599.3943);
   p2_sigma_et_full_window_11x12->SetEntries(1027108);
   p2_sigma_et_full_window_11x12->SetStats(0);
   p2_sigma_et_full_window_11x12->SetLineWidth(2);
   p2_sigma_et_full_window_11x12->SetMarkerStyle(20);
   p2_sigma_et_full_window_11x12->SetMarkerSize(1.2);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_et_full_window_11x12->GetXaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_11x12->GetXaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitle("#bar{#sigma}^{11x12} [GeV]");
   p2_sigma_et_full_window_11x12->GetYaxis()->SetNdivisions(505);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_et_full_window_11x12->GetYaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetLabelFont(42);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleOffset(1);
   p2_sigma_et_full_window_11x12->GetZaxis()->SetTitleFont(42);
   p2_sigma_et_full_window_11x12->Draw("");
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

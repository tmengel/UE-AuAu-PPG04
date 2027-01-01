#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_20x20()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.00138134,90.66667,9.387836);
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
   Double_t xAxis[9] = {0, 10, 20, 30, 40, 50, 60, 70, 80}; 
   
   TProfile *p2_sigma_course_full_window_20x20 = new TProfile("p2_sigma_course_full_window_20x20","p2_sigma_course_full_window_20x20",8, xAxis   p2_sigma_course_full_window_20x20->SetBinEntries(1,95004);
   p2_sigma_course_full_window_20x20->SetBinEntries(2,108849);
   p2_sigma_course_full_window_20x20->SetBinEntries(3,110276);
   p2_sigma_course_full_window_20x20->SetBinEntries(4,110721);
   p2_sigma_course_full_window_20x20->SetBinEntries(5,110995);
   p2_sigma_course_full_window_20x20->SetBinEntries(6,111325);
   p2_sigma_course_full_window_20x20->SetBinEntries(7,111428);
   p2_sigma_course_full_window_20x20->SetBinEntries(8,111906);
   p2_sigma_course_full_window_20x20->SetBinEntries(9,156604);
   p2_sigma_course_full_window_20x20->SetBinContent(1,812375);
   p2_sigma_course_full_window_20x20->SetBinContent(2,807107.4);
   p2_sigma_course_full_window_20x20->SetBinContent(3,678599.2);
   p2_sigma_course_full_window_20x20->SetBinContent(4,541690.9);
   p2_sigma_course_full_window_20x20->SetBinContent(5,418296.1);
   p2_sigma_course_full_window_20x20->SetBinContent(6,318988.1);
   p2_sigma_course_full_window_20x20->SetBinContent(7,244746.2);
   p2_sigma_course_full_window_20x20->SetBinContent(8,196053.7);
   p2_sigma_course_full_window_20x20->SetBinContent(9,227944.4);
   p2_sigma_course_full_window_20x20->SetBinError(1,2800.957);
   p2_sigma_course_full_window_20x20->SetBinError(2,2614.736);
   p2_sigma_course_full_window_20x20->SetBinError(3,2193.098);
   p2_sigma_course_full_window_20x20->SetBinError(4,1751.801);
   p2_sigma_course_full_window_20x20->SetBinError(5,1352.167);
   p2_sigma_course_full_window_20x20->SetBinError(6,1030.236);
   p2_sigma_course_full_window_20x20->SetBinError(7,790.0233);
   p2_sigma_course_full_window_20x20->SetBinError(8,629.2944);
   p2_sigma_course_full_window_20x20->SetBinError(9,615.8308);
   p2_sigma_course_full_window_20x20->SetEntries(1027108);
   p2_sigma_course_full_window_20x20->SetStats(0);
   p2_sigma_course_full_window_20x20->SetLineWidth(2);
   p2_sigma_course_full_window_20x20->SetMarkerStyle(20);
   p2_sigma_course_full_window_20x20->SetMarkerSize(1.2);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_20x20->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_20x20->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetTitle("#bar{#sigma}^{20x20} [GeV]");
   p2_sigma_course_full_window_20x20->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_20x20->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_20x20->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_20x20->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_20x20->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_20x20->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_20x20->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_20x20->Draw("");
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
      tex = new TLatex(0.45,0.75,"20x20 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

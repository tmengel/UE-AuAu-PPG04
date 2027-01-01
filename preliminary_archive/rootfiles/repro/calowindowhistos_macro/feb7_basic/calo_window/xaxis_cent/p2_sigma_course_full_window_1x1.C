#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_1x1()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.03600919,90.66667,0.5988492);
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
   
   TProfile *p2_sigma_course_full_window_1x1 = new TProfile("p2_sigma_course_full_window_1x1","p2_sigma_course_full_window_1x1",8, xAxis   p2_sigma_course_full_window_1x1->SetBinEntries(1,95004);
   p2_sigma_course_full_window_1x1->SetBinEntries(2,108849);
   p2_sigma_course_full_window_1x1->SetBinEntries(3,110276);
   p2_sigma_course_full_window_1x1->SetBinEntries(4,110721);
   p2_sigma_course_full_window_1x1->SetBinEntries(5,110995);
   p2_sigma_course_full_window_1x1->SetBinEntries(6,111325);
   p2_sigma_course_full_window_1x1->SetBinEntries(7,111428);
   p2_sigma_course_full_window_1x1->SetBinEntries(8,111906);
   p2_sigma_course_full_window_1x1->SetBinEntries(9,156604);
   p2_sigma_course_full_window_1x1->SetBinContent(1,52170.33);
   p2_sigma_course_full_window_1x1->SetBinContent(2,50267.77);
   p2_sigma_course_full_window_1x1->SetBinContent(3,42341.17);
   p2_sigma_course_full_window_1x1->SetBinContent(4,35029.06);
   p2_sigma_course_full_window_1x1->SetBinContent(5,28551.63);
   p2_sigma_course_full_window_1x1->SetBinContent(6,23085.5);
   p2_sigma_course_full_window_1x1->SetBinContent(7,18738.99);
   p2_sigma_course_full_window_1x1->SetBinContent(8,15767.94);
   p2_sigma_course_full_window_1x1->SetBinContent(9,19219.62);
   p2_sigma_course_full_window_1x1->SetBinError(1,169.6918);
   p2_sigma_course_full_window_1x1->SetBinError(2,152.9018);
   p2_sigma_course_full_window_1x1->SetBinError(3,128.0757);
   p2_sigma_course_full_window_1x1->SetBinError(4,105.8757);
   p2_sigma_course_full_window_1x1->SetBinError(5,86.30605);
   p2_sigma_course_full_window_1x1->SetBinError(6,69.7597);
   p2_sigma_course_full_window_1x1->SetBinError(7,56.59625);
   p2_sigma_course_full_window_1x1->SetBinError(8,47.43692);
   p2_sigma_course_full_window_1x1->SetBinError(9,48.72916);
   p2_sigma_course_full_window_1x1->SetEntries(1027108);
   p2_sigma_course_full_window_1x1->SetStats(0);
   p2_sigma_course_full_window_1x1->SetLineWidth(2);
   p2_sigma_course_full_window_1x1->SetMarkerStyle(20);
   p2_sigma_course_full_window_1x1->SetMarkerSize(1.2);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_1x1->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_1x1->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetTitle("#bar{#sigma}^{1x1} [GeV]");
   p2_sigma_course_full_window_1x1->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_1x1->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_1x1->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_1x1->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_1x1->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_1x1->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_1x1->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_1x1->Draw("");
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
      tex = new TLatex(0.45,0.75,"1x1 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

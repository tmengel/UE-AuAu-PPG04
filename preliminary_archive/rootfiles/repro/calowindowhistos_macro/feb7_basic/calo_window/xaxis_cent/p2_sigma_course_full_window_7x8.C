#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_7x8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.07845636,90.66667,6.021784);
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
   
   TProfile *p2_sigma_course_full_window_7x8 = new TProfile("p2_sigma_course_full_window_7x8","p2_sigma_course_full_window_7x8",8, xAxis   p2_sigma_course_full_window_7x8->SetBinEntries(1,95004);
   p2_sigma_course_full_window_7x8->SetBinEntries(2,108849);
   p2_sigma_course_full_window_7x8->SetBinEntries(3,110276);
   p2_sigma_course_full_window_7x8->SetBinEntries(4,110721);
   p2_sigma_course_full_window_7x8->SetBinEntries(5,110995);
   p2_sigma_course_full_window_7x8->SetBinEntries(6,111325);
   p2_sigma_course_full_window_7x8->SetBinEntries(7,111428);
   p2_sigma_course_full_window_7x8->SetBinEntries(8,111906);
   p2_sigma_course_full_window_7x8->SetBinEntries(9,156604);
   p2_sigma_course_full_window_7x8->SetBinContent(1,522110.2);
   p2_sigma_course_full_window_7x8->SetBinContent(2,515716.9);
   p2_sigma_course_full_window_7x8->SetBinContent(3,433469.1);
   p2_sigma_course_full_window_7x8->SetBinContent(4,349502.9);
   p2_sigma_course_full_window_7x8->SetBinContent(5,273740);
   p2_sigma_course_full_window_7x8->SetBinContent(6,211816.8);
   p2_sigma_course_full_window_7x8->SetBinContent(7,164479.6);
   p2_sigma_course_full_window_7x8->SetBinContent(8,132748.4);
   p2_sigma_course_full_window_7x8->SetBinContent(9,155863.1);
   p2_sigma_course_full_window_7x8->SetBinError(1,1711.019);
   p2_sigma_course_full_window_7x8->SetBinError(2,1582.939);
   p2_sigma_course_full_window_7x8->SetBinError(3,1325.305);
   p2_sigma_course_full_window_7x8->SetBinError(4,1068.5);
   p2_sigma_course_full_window_7x8->SetBinError(5,837.1129);
   p2_sigma_course_full_window_7x8->SetBinError(6,647.5037);
   p2_sigma_course_full_window_7x8->SetBinError(7,502.446);
   p2_sigma_course_full_window_7x8->SetBinError(8,403.6942);
   p2_sigma_course_full_window_7x8->SetBinError(9,398.6514);
   p2_sigma_course_full_window_7x8->SetEntries(1027108);
   p2_sigma_course_full_window_7x8->SetStats(0);
   p2_sigma_course_full_window_7x8->SetLineWidth(2);
   p2_sigma_course_full_window_7x8->SetMarkerStyle(20);
   p2_sigma_course_full_window_7x8->SetMarkerSize(1.2);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_7x8->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_7x8->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitle("#bar{#sigma}^{7x8} [GeV]");
   p2_sigma_course_full_window_7x8->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_7x8->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_7x8->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_7x8->Draw("");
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
      tex = new TLatex(0.45,0.75,"7x8 Towers");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

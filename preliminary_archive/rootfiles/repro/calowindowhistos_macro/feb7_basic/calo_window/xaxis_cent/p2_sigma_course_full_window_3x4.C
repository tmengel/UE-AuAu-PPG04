#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_3x4()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,0.08447611,90.66667,2.474707);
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
   
   TProfile *p2_sigma_course_full_window_3x4 = new TProfile("p2_sigma_course_full_window_3x4","p2_sigma_course_full_window_3x4",8, xAxis   p2_sigma_course_full_window_3x4->SetBinEntries(1,95004);
   p2_sigma_course_full_window_3x4->SetBinEntries(2,108849);
   p2_sigma_course_full_window_3x4->SetBinEntries(3,110276);
   p2_sigma_course_full_window_3x4->SetBinEntries(4,110721);
   p2_sigma_course_full_window_3x4->SetBinEntries(5,110995);
   p2_sigma_course_full_window_3x4->SetBinEntries(6,111325);
   p2_sigma_course_full_window_3x4->SetBinEntries(7,111428);
   p2_sigma_course_full_window_3x4->SetBinEntries(8,111906);
   p2_sigma_course_full_window_3x4->SetBinEntries(9,156604);
   p2_sigma_course_full_window_3x4->SetBinContent(1,215041.6);
   p2_sigma_course_full_window_3x4->SetBinContent(2,208414);
   p2_sigma_course_full_window_3x4->SetBinContent(3,175029.8);
   p2_sigma_course_full_window_3x4->SetBinContent(4,143207.3);
   p2_sigma_course_full_window_3x4->SetBinContent(5,114803.5);
   p2_sigma_course_full_window_3x4->SetBinContent(6,90995.79);
   p2_sigma_course_full_window_3x4->SetBinContent(7,72188.42);
   p2_sigma_course_full_window_3x4->SetBinContent(8,59305.01);
   p2_sigma_course_full_window_3x4->SetBinContent(9,70625.8);
   p2_sigma_course_full_window_3x4->SetBinError(1,700.304);
   p2_sigma_course_full_window_3x4->SetBinError(2,634.9349);
   p2_sigma_course_full_window_3x4->SetBinError(3,530.5471);
   p2_sigma_course_full_window_3x4->SetBinError(4,433.8953);
   p2_sigma_course_full_window_3x4->SetBinError(5,347.9798);
   p2_sigma_course_full_window_3x4->SetBinError(6,275.8376);
   p2_sigma_course_full_window_3x4->SetBinError(7,218.7886);
   p2_sigma_course_full_window_3x4->SetBinError(8,179.0249);
   p2_sigma_course_full_window_3x4->SetBinError(9,179.5036);
   p2_sigma_course_full_window_3x4->SetEntries(1027108);
   p2_sigma_course_full_window_3x4->SetStats(0);
   p2_sigma_course_full_window_3x4->SetLineWidth(2);
   p2_sigma_course_full_window_3x4->SetMarkerStyle(20);
   p2_sigma_course_full_window_3x4->SetMarkerSize(1.2);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_3x4->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_3x4->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitle("#bar{#sigma}^{3x4} [GeV]");
   p2_sigma_course_full_window_3x4->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_3x4->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_3x4->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_3x4->Draw("");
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

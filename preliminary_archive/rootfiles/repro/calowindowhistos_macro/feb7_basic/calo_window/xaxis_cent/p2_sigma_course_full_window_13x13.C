#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_13x13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:44:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.01865815,90.66667,10.50672);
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
   
   TProfile *p2_sigma_course_full_window_13x13 = new TProfile("p2_sigma_course_full_window_13x13","p2_sigma_course_full_window_13x13",8, xAxis   p2_sigma_course_full_window_13x13->SetBinEntries(1,95004);
   p2_sigma_course_full_window_13x13->SetBinEntries(2,108849);
   p2_sigma_course_full_window_13x13->SetBinEntries(3,110276);
   p2_sigma_course_full_window_13x13->SetBinEntries(4,110721);
   p2_sigma_course_full_window_13x13->SetBinEntries(5,110995);
   p2_sigma_course_full_window_13x13->SetBinEntries(6,111325);
   p2_sigma_course_full_window_13x13->SetBinEntries(7,111428);
   p2_sigma_course_full_window_13x13->SetBinEntries(8,111906);
   p2_sigma_course_full_window_13x13->SetBinEntries(9,156604);
   p2_sigma_course_full_window_13x13->SetBinContent(1,909396.8);
   p2_sigma_course_full_window_13x13->SetBinContent(2,918559.9);
   p2_sigma_course_full_window_13x13->SetBinContent(3,775609.7);
   p2_sigma_course_full_window_13x13->SetBinContent(4,617100);
   p2_sigma_course_full_window_13x13->SetBinContent(5,473028.9);
   p2_sigma_course_full_window_13x13->SetBinContent(6,357711.4);
   p2_sigma_course_full_window_13x13->SetBinContent(7,272872.6);
   p2_sigma_course_full_window_13x13->SetBinContent(8,217498);
   p2_sigma_course_full_window_13x13->SetBinContent(9,253375.1);
   p2_sigma_course_full_window_13x13->SetBinError(1,3030.551);
   p2_sigma_course_full_window_13x13->SetBinError(2,2870.715);
   p2_sigma_course_full_window_13x13->SetBinError(3,2417.275);
   p2_sigma_course_full_window_13x13->SetBinError(4,1924.095);
   p2_sigma_course_full_window_13x13->SetBinError(5,1475.112);
   p2_sigma_course_full_window_13x13->SetBinError(6,1114.486);
   p2_sigma_course_full_window_13x13->SetBinError(7,848.9147);
   p2_sigma_course_full_window_13x13->SetBinError(8,673.1065);
   p2_sigma_course_full_window_13x13->SetBinError(9,659.3201);
   p2_sigma_course_full_window_13x13->SetEntries(1027108);
   p2_sigma_course_full_window_13x13->SetStats(0);
   p2_sigma_course_full_window_13x13->SetLineWidth(2);
   p2_sigma_course_full_window_13x13->SetMarkerStyle(20);
   p2_sigma_course_full_window_13x13->SetMarkerSize(1.2);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetTitle("Centrality [%]");
   p2_sigma_course_full_window_13x13->GetXaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_13x13->GetXaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetTitle("#bar{#sigma}^{13x13} [GeV]");
   p2_sigma_course_full_window_13x13->GetYaxis()->SetNdivisions(505);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetTitleOffset(1.4);
   p2_sigma_course_full_window_13x13->GetYaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_13x13->GetZaxis()->SetLabelFont(42);
   p2_sigma_course_full_window_13x13->GetZaxis()->SetLabelSize(0.05);
   p2_sigma_course_full_window_13x13->GetZaxis()->SetTitleSize(0.05);
   p2_sigma_course_full_window_13x13->GetZaxis()->SetTitleOffset(1);
   p2_sigma_course_full_window_13x13->GetZaxis()->SetTitleFont(42);
   p2_sigma_course_full_window_13x13->Draw("");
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

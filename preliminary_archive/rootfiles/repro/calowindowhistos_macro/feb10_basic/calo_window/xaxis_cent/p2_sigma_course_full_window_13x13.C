#ifdef __CLING__
#pragma cling optimize(0)
#endif
void p2_sigma_course_full_window_13x13()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:33:46 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-16,-0.02040768,90.66667,10.51466);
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
   
   TProfile *p2_sigma_course_full_window_13x13 = new TProfile("p2_sigma_course_full_window_13x13","p2_sigma_course_full_window_13x13",8, xAxis   p2_sigma_course_full_window_13x13->SetBinEntries(1,98852);
   p2_sigma_course_full_window_13x13->SetBinEntries(2,110450);
   p2_sigma_course_full_window_13x13->SetBinEntries(3,110257);
   p2_sigma_course_full_window_13x13->SetBinEntries(4,110141);
   p2_sigma_course_full_window_13x13->SetBinEntries(5,109952);
   p2_sigma_course_full_window_13x13->SetBinEntries(6,110292);
   p2_sigma_course_full_window_13x13->SetBinEntries(7,110253);
   p2_sigma_course_full_window_13x13->SetBinEntries(8,110649);
   p2_sigma_course_full_window_13x13->SetBinEntries(9,154796);
   p2_sigma_course_full_window_13x13->SetBinContent(1,946943.8);
   p2_sigma_course_full_window_13x13->SetBinContent(2,932725.2);
   p2_sigma_course_full_window_13x13->SetBinContent(3,775701.7);
   p2_sigma_course_full_window_13x13->SetBinContent(4,613924.8);
   p2_sigma_course_full_window_13x13->SetBinContent(5,468722);
   p2_sigma_course_full_window_13x13->SetBinContent(6,354396.3);
   p2_sigma_course_full_window_13x13->SetBinContent(7,269980.3);
   p2_sigma_course_full_window_13x13->SetBinContent(8,215062.1);
   p2_sigma_course_full_window_13x13->SetBinContent(9,250457.5);
   p2_sigma_course_full_window_13x13->SetBinError(1,3093.863);
   p2_sigma_course_full_window_13x13->SetBinError(2,2893.816);
   p2_sigma_course_full_window_13x13->SetBinError(3,2417.79);
   p2_sigma_course_full_window_13x13->SetBinError(4,1919.242);
   p2_sigma_course_full_window_13x13->SetBinError(5,1468.62);
   p2_sigma_course_full_window_13x13->SetBinError(6,1109.32);
   p2_sigma_course_full_window_13x13->SetBinError(7,844.3814);
   p2_sigma_course_full_window_13x13->SetBinError(8,669.3331);
   p2_sigma_course_full_window_13x13->SetBinError(9,655.5349);
   p2_sigma_course_full_window_13x13->SetEntries(1025642);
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

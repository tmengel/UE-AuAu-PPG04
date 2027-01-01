#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent17()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.8947,227.8704,3638.403);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_nwindows_cent17_fx1098[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent17_fy1098[8] = { 1528.32, 1451.519, 2634.183, 2250.065, 1819.901, 1389.798, 1021.079, 360.8231 };
   Double_t g_nwindows_cent17_fex1098[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent17_fey1098[8] = { 0, 0.0006985145, 0.006352466, 0.01972229, 0.03022125, 0.03566327, 0.0442278, 0.01900535 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent17_fx1098,g_nwindows_cent17_fy1098,g_nwindows_cent17_fex1098,g_nwindows_cent17_fey1098);
   gre->SetName("g_nwindows_cent17");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent171098 = new TH1F("Graph_g_nwindows_cent171098","Graph",100,0,185.8);
   Graph_g_nwindows_cent171098->SetMinimum(1);
   Graph_g_nwindows_cent171098->SetMaximum(3424.438);
   Graph_g_nwindows_cent171098->SetDirectory(nullptr);
   Graph_g_nwindows_cent171098->SetStats(0);
   Graph_g_nwindows_cent171098->SetLineWidth(2);
   Graph_g_nwindows_cent171098->SetMarkerStyle(20);
   Graph_g_nwindows_cent171098->SetMarkerSize(1.2);
   Graph_g_nwindows_cent171098->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent171098->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent171098->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent171098->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent171098->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent171098->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent171098->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent171098->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent171098->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent171098->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent171098->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent171098->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent171098->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent171098->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent171098->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent171098->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent171098->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent171098->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent171098->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent171098->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent171098);
   
   gre->Draw("apl");
   TLatex *   tex = new TLatex(0.55,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.55,0.75,"34-36%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

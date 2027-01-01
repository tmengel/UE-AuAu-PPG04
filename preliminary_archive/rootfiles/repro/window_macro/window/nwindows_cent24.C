#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent24()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.9051,227.8704,3638.462);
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
   
   Double_t g_nwindows_cent24_fx1105[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent24_fy1105[8] = { 1528.32, 1451.52, 2634.226, 2250.196, 1820.096, 1390.008, 1021.349, 360.9265 };
   Double_t g_nwindows_cent24_fex1105[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent24_fey1105[8] = { 0, 0, 0.003118533, 0.009737537, 0.01485857, 0.0186744, 0.02247905, 0.009146716 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent24_fx1105,g_nwindows_cent24_fy1105,g_nwindows_cent24_fex1105,g_nwindows_cent24_fey1105);
   gre->SetName("g_nwindows_cent24");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent241105 = new TH1F("Graph_g_nwindows_cent241105","Graph",100,0,185.8);
   Graph_g_nwindows_cent241105->SetMinimum(1);
   Graph_g_nwindows_cent241105->SetMaximum(3424.494);
   Graph_g_nwindows_cent241105->SetDirectory(nullptr);
   Graph_g_nwindows_cent241105->SetStats(0);
   Graph_g_nwindows_cent241105->SetLineWidth(2);
   Graph_g_nwindows_cent241105->SetMarkerStyle(20);
   Graph_g_nwindows_cent241105->SetMarkerSize(1.2);
   Graph_g_nwindows_cent241105->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent241105->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent241105->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent241105->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent241105->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent241105->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent241105->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent241105->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent241105->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent241105->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent241105->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent241105->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent241105->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent241105->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent241105->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent241105->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent241105->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent241105->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent241105->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent241105->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent241105);
   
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
      tex = new TLatex(0.55,0.75,"48-50%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}

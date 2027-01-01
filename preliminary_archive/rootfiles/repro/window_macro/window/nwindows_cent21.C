#ifdef __CLING__
#pragma cling optimize(0)
#endif
void nwindows_cent21()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:32 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-640.902,227.8704,3638.445);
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
   
   Double_t g_nwindows_cent21_fx1102[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_nwindows_cent21_fy1102[8] = { 1528.32, 1451.52, 2634.213, 2250.159, 1820.049, 1389.964, 1021.28, 360.8969 };
   Double_t g_nwindows_cent21_fex1102[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_nwindows_cent21_fey1102[8] = { 0, 0, 0.004315643, 0.01262027, 0.01835034, 0.02091256, 0.02757411, 0.01208842 };
   TGraphErrors *gre = new TGraphErrors(8,g_nwindows_cent21_fx1102,g_nwindows_cent21_fy1102,g_nwindows_cent21_fex1102,g_nwindows_cent21_fey1102);
   gre->SetName("g_nwindows_cent21");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_nwindows_cent211102 = new TH1F("Graph_g_nwindows_cent211102","Graph",100,0,185.8);
   Graph_g_nwindows_cent211102->SetMinimum(1);
   Graph_g_nwindows_cent211102->SetMaximum(3424.477);
   Graph_g_nwindows_cent211102->SetDirectory(nullptr);
   Graph_g_nwindows_cent211102->SetStats(0);
   Graph_g_nwindows_cent211102->SetLineWidth(2);
   Graph_g_nwindows_cent211102->SetMarkerStyle(20);
   Graph_g_nwindows_cent211102->SetMarkerSize(1.2);
   Graph_g_nwindows_cent211102->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_nwindows_cent211102->GetXaxis()->SetRange(1,101);
   Graph_g_nwindows_cent211102->GetXaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent211102->GetXaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent211102->GetXaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent211102->GetXaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent211102->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent211102->GetXaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent211102->GetYaxis()->SetTitle("#bar{N}_{windows}");
   Graph_g_nwindows_cent211102->GetYaxis()->SetNdivisions(505);
   Graph_g_nwindows_cent211102->GetYaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent211102->GetYaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent211102->GetYaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent211102->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_nwindows_cent211102->GetYaxis()->SetTitleFont(42);
   Graph_g_nwindows_cent211102->GetZaxis()->SetLabelFont(42);
   Graph_g_nwindows_cent211102->GetZaxis()->SetLabelSize(0.05);
   Graph_g_nwindows_cent211102->GetZaxis()->SetTitleSize(0.05);
   Graph_g_nwindows_cent211102->GetZaxis()->SetTitleOffset(1);
   Graph_g_nwindows_cent211102->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_nwindows_cent211102);
   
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
      tex = new TLatex(0.55,0.75,"42-44%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
